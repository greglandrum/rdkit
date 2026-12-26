//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "ArrowSubstructLibrary.h"

#include <DataStructs/BitOps.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <RDGeneral/BadFileException.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>

#include <arrow/array.h>
#include <arrow/builder.h>
#include <arrow/io/file.h>
#include <arrow/io/memory.h>
#include <arrow/ipc/reader.h>
#include <arrow/ipc/writer.h>
#include <arrow/record_batch.h>
#include <arrow/result.h>
#include <arrow/table.h>
#include <arrow/type.h>
#include <arrow/util/compression.h>
#include <arrow/util/key_value_metadata.h>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <parquet/properties.h>
#include <parquet/schema.h>

#include <algorithm>
#include <charconv>
#include <filesystem>
#include <limits>
#include <set>
#include <string_view>
#include <system_error>

namespace RDKit {

using Options = ArrowSubstructLibraryOptions;

namespace {
// ---------------------------
// metadata. The schema has the information about the library as a whole and
// each field is labelled with its role
const std::string versionKey = "rdkit.substructlibrary.version";
const std::string molFormatKey = "rdkit.substructlibrary.mol_format";
const std::string fpTypeKey = "rdkit.substructlibrary.fingerprint_type";
const std::string numBitsKey = "rdkit.substructlibrary.fingerprint_num_bits";
const std::string roleKey = "rdkit.substructlibrary.role";

constexpr unsigned int currentVersion = 1;

const std::string pickleFormat = "pickle";
const std::string trustedSmilesFormat = "trusted_smiles";

const std::string noFp = "none";
const std::string patternFp = "pattern";
const std::string tautomerPatternFp = "tautomer_pattern";

const std::string molRole = "mol";
const std::string fpRole = "fingerprint";
const std::string keyRole = "key";

void check(const arrow::Status &status) {
  if (!status.ok()) {
    throw ValueErrorException("Arrow error: " + status.ToString());
  }
}
template <typename T>
T check(arrow::Result<T> result) {
  check(result.status());
  return std::move(result).ValueUnsafe();
}
template <typename T>
T checkFile(arrow::Result<T> result, const std::string &filename) {
  if (!result.ok()) {
    throw BadFileException("Problems with file " + filename + ": " +
                           result.status().ToString());
  }
  return std::move(result).ValueUnsafe();
}

bool hasFingerprints(const Options &options) {
  return options.fingerprintType != Options::FingerprintType::None;
}

unsigned int numFpBytes(const Options &options) {
  return options.numBits / 8 + (options.numBits % 8 ? 1 : 0);
}

void validateOptions(const Options &options) {
  if (!options.batchSize) {
    throw ValueErrorException("batchSize must be positive");
  }
  if (hasFingerprints(options) && !options.numBits) {
    throw ValueErrorException("numBits must be positive");
  }
  std::vector<std::string> names{options.molColumn};
  if (hasFingerprints(options)) {
    names.push_back(options.fingerprintColumn);
  }
  names.insert(names.end(), options.keyColumns.begin(),
               options.keyColumns.end());
  std::set<std::string> seen;
  for (const auto &name : names) {
    if (name.empty()) {
      throw ValueErrorException("column names cannot be empty");
    }
    if (!seen.insert(name).second) {
      throw ValueErrorException("duplicate column name: " + name);
    }
  }
}

std::shared_ptr<arrow::Schema> makeSchema(const Options &options) {
  auto roleMetadata = [](const std::string &role) {
    return arrow::key_value_metadata({roleKey}, {role});
  };
  const bool isPickle = options.molFormat == Options::MolFormat::Pickle;
  arrow::FieldVector fields{arrow::field(
      options.molColumn, isPickle ? arrow::binary() : arrow::utf8(), false,
      roleMetadata(molRole))};
  std::vector<std::string> keys{versionKey, molFormatKey, fpTypeKey};
  std::vector<std::string> values{std::to_string(currentVersion),
                                  isPickle ? pickleFormat : trustedSmilesFormat,
                                  noFp};
  if (hasFingerprints(options)) {
    fields.push_back(
        arrow::field(options.fingerprintColumn,
                     arrow::fixed_size_binary(rdcast<int>(numFpBytes(options))),
                     false, roleMetadata(fpRole)));
    values.back() = options.fingerprintType == Options::FingerprintType::Pattern
                        ? patternFp
                        : tautomerPatternFp;
    keys.push_back(numBitsKey);
    values.push_back(std::to_string(options.numBits));
  }
  for (const auto &key : options.keyColumns) {
    fields.push_back(
        arrow::field(key, arrow::utf8(), true, roleMetadata(keyRole)));
  }
  return arrow::schema(std::move(fields),
                       arrow::key_value_metadata(keys, values));
}

unsigned int parseUnsigned(const std::string &text, const std::string &what) {
  unsigned int res = 0;
  const auto end = text.data() + text.size();
  const auto [ptr, ec] = std::from_chars(text.data(), end, res);
  if (ec != std::errc() || ptr != end) {
    throw ValueErrorException("bad value for " + what + ": " + text);
  }
  return res;
}

// reconstruct the options from the metadata in the schema
Options optionsFromSchema(const arrow::Schema &schema) {
  const auto metadata = schema.metadata();
  auto getValue = [&metadata](const std::string &key) -> std::string {
    if (!metadata || !metadata->Contains(key)) {
      throw ValueErrorException(
          "Arrow schema does not have the RDKit metadata field " + key +
          ". Please provide ArrowSubstructLibraryOptions to use this table.");
    }
    return check(metadata->Get(key));
  };
  const auto version = parseUnsigned(getValue(versionKey), versionKey);
  if (!version || version > currentVersion) {
    throw ValueErrorException("unsupported ArrowSubstructLibrary version: " +
                              std::to_string(version));
  }

  Options options;
  const auto molFormat = getValue(molFormatKey);
  if (molFormat == pickleFormat) {
    options.molFormat = Options::MolFormat::Pickle;
  } else if (molFormat == trustedSmilesFormat) {
    options.molFormat = Options::MolFormat::TrustedSmiles;
  } else {
    throw ValueErrorException("unrecognized molecule format: " + molFormat);
  }
  const auto fpType = getValue(fpTypeKey);
  if (fpType == noFp) {
    options.fingerprintType = Options::FingerprintType::None;
  } else if (fpType == patternFp) {
    options.fingerprintType = Options::FingerprintType::Pattern;
  } else if (fpType == tautomerPatternFp) {
    options.fingerprintType = Options::FingerprintType::TautomerPattern;
  } else {
    throw ValueErrorException("unrecognized fingerprint type: " + fpType);
  }
  if (hasFingerprints(options)) {
    options.numBits = parseUnsigned(getValue(numBitsKey), numBitsKey);
  }

  unsigned int numMolColumns = 0;
  unsigned int numFpColumns = 0;
  for (const auto &field : schema.fields()) {
    if (!field->metadata() || !field->metadata()->Contains(roleKey)) {
      continue;
    }
    const auto role = check(field->metadata()->Get(roleKey));
    if (role == molRole) {
      options.molColumn = field->name();
      ++numMolColumns;
    } else if (role == fpRole) {
      options.fingerprintColumn = field->name();
      ++numFpColumns;
    } else if (role == keyRole) {
      options.keyColumns.push_back(field->name());
    }
  }
  if (numMolColumns != 1 ||
      numFpColumns != (hasFingerprints(options) ? 1u : 0u)) {
    throw ValueErrorException(
        "could not identify the molecule and fingerprint columns from the "
        "metadata in the Arrow schema");
  }
  return options;
}

const std::shared_ptr<arrow::Table> &checkTable(
    const std::shared_ptr<arrow::Table> &table) {
  if (!table) {
    throw ValueErrorException("no Arrow table provided");
  }
  return table;
}

}  // namespace

namespace detail {

//! Holds the data.
/*!
   New rows are accumulated in a write buffer and converted to an (immutable)
   RecordBatch once there are batchSize of them.
*/
class ArrowSubstructStore {
 public:
  explicit ArrowSubstructStore(const Options &options) : d_options(options) {
    validateOptions(d_options);
    d_schema = makeSchema(d_options);
    d_pending.keys.resize(d_options.keyColumns.size());
  }

  ArrowSubstructStore(const arrow::Table &table, const Options &options)
      : ArrowSubstructStore(options) {
    // get the columns we need, in the order we need them
    arrow::ChunkedArrayVector columns;
    for (const auto &field : d_schema->fields()) {
      const auto indices = table.schema()->GetAllFieldIndices(field->name());
      if (indices.size() != 1) {
        throw ValueErrorException(
            (indices.empty() ? "column not found in Arrow table: "
                             : "column name is not unique in Arrow table: ") +
            field->name());
      }
      const auto &column = table.column(indices[0]);
      if (!column->type()->Equals(*field->type())) {
        throw ValueErrorException("column " + field->name() + " has type " +
                                  column->type()->ToString() + ", expected " +
                                  field->type()->ToString());
      }
      if (!field->nullable() && column->null_count()) {
        throw ValueErrorException("column " + field->name() +
                                  " contains null values");
      }
      columns.push_back(column);
    }
    auto selected =
        arrow::Table::Make(d_schema, std::move(columns), table.num_rows());
    check(selected->Validate());
    // this takes care of columns which aren't all chunked the same way
    arrow::TableBatchReader reader(*selected);
    for (auto &batch : check(reader.ToRecordBatches())) {
      addBatch(std::move(batch));
    }
  }

  const Options &options() const { return d_options; }
  const std::shared_ptr<arrow::Schema> &schema() const { return d_schema; }
  unsigned int size() const {
    return d_numBatched + rdcast<unsigned int>(d_pending.mols.size());
  }

  //! the views returned here are valid until the library is modified
  std::string_view molData(unsigned int idx) const {
    const auto [batch, row] = locate(idx);
    return batch ? batch->mols->GetView(row)
                 : std::string_view(d_pending.mols[row]);
  }
  std::string_view fpData(unsigned int idx) const {
    const auto [batch, row] = locate(idx);
    if (batch) {
      return batch->fps->GetView(row);
    }
    const auto nBytes = numFpBytes(d_options);
    return std::string_view(d_pending.fps).substr(row * nBytes, nBytes);
  }
  std::optional<std::string> key(unsigned int idx, size_t column) const {
    const auto [batch, row] = locate(idx);
    if (!batch) {
      return d_pending.keys[column][row];
    }
    const auto &keys = *batch->keys[column];
    if (keys.IsNull(row)) {
      return std::nullopt;
    }
    return keys.GetString(row);
  }

  std::unique_ptr<RWMol> mol(unsigned int idx) const {
    const std::string data(molData(idx));
    if (d_options.molFormat == Options::MolFormat::Pickle) {
      return std::make_unique<RWMol>(data);
    }
    // this needs to stay in sync with CachedTrustedSmilesMolHolder
    std::unique_ptr<RWMol> res(SmilesToMol(data, 0, false));
    if (res) {
      res->updatePropertyCache();
    }
    return res;
  }

  unsigned int addMol(const ROMol &mol, const FPHolderBase *fpHolder) {
    checkSize(1);
    // do everything which could fail before starting to modify the data
    std::string data;
    if (d_options.molFormat == Options::MolFormat::Pickle) {
      MolPickler::pickleMol(mol, data);
    } else {
      data = MolToSmiles(mol);
    }
    std::string fpText;
    if (fpHolder) {
      std::unique_ptr<ExplicitBitVect> fp(fpHolder->makeFingerprint(mol));
      fpText = BitVectToBinaryText(*fp);
    }
    std::vector<std::optional<std::string>> keys;
    for (const auto &column : d_options.keyColumns) {
      std::string value;
      if (mol.getPropIfPresent(column, value)) {
        keys.emplace_back(std::move(value));
      } else {
        keys.emplace_back(std::nullopt);
      }
    }
    size_t numBytes = data.size() + fpText.size();
    for (const auto &key : keys) {
      numBytes += key ? key->size() : 0;
    }
    if (!d_pending.mols.empty() &&
        d_pending.numBytes + numBytes > maxBatchBytes) {
      flush();
    }

    d_pending.numBytes += numBytes;
    d_pending.mols.push_back(std::move(data));
    d_pending.fps += fpText;
    for (size_t i = 0; i < keys.size(); ++i) {
      d_pending.keys[i].push_back(std::move(keys[i]));
    }
    if (d_pending.mols.size() >= d_options.batchSize) {
      flush();
    }
    return size() - 1;
  }

  std::shared_ptr<arrow::Table> table() const {
    arrow::RecordBatchVector batches;
    batches.reserve(d_batches.size() + 1);
    for (const auto &batch : d_batches) {
      batches.push_back(batch.batch);
    }
    if (!d_pending.mols.empty()) {
      batches.push_back(pendingToBatch());
    }
    return check(arrow::Table::FromRecordBatches(d_schema, batches));
  }

 private:
  struct Batch {
    std::shared_ptr<arrow::RecordBatch> batch;
    unsigned int start;  // index of the first row
    // typed pointers to the columns of the batch.
    // n.b. StringArray is derived from BinaryArray
    const arrow::BinaryArray *mols;
    const arrow::FixedSizeBinaryArray *fps;
    std::vector<const arrow::StringArray *> keys;
  };
  struct Pending {
    std::vector<std::string> mols;
    std::string fps;
    std::vector<std::vector<std::optional<std::string>>> keys;
    size_t numBytes = 0;
  };
  // Arrow uses 32bit offsets for binary and utf8 arrays, so the amount of data
  // in a single batch is limited to 2GB. Stay well below that.
  static constexpr size_t maxBatchBytes = size_t{1} << 30;

  void checkSize(int64_t numToAdd) const {
    if (numToAdd > static_cast<int64_t>(
                       std::numeric_limits<unsigned int>::max() - size())) {
      throw ValueErrorException("too many rows for an ArrowSubstructLibrary");
    }
  }

  // returns the batch containing a row and the index of the row in that batch.
  // The batch is null if the row is in the write buffer
  std::pair<const Batch *, size_t> locate(unsigned int idx) const {
    if (idx >= size()) {
      throw IndexErrorException(idx);
    }
    if (idx >= d_numBatched) {
      return {nullptr, idx - d_numBatched};
    }
    const auto next = std::upper_bound(
        d_batches.begin(), d_batches.end(), idx,
        [](unsigned int val, const Batch &batch) { return val < batch.start; });
    const auto &batch = *std::prev(next);
    return {&batch, idx - batch.start};
  }

  void addBatch(std::shared_ptr<arrow::RecordBatch> recordBatch) {
    const auto numRows = recordBatch->num_rows();
    if (!numRows) {
      return;
    }
    checkSize(numRows);
    Batch batch;
    batch.start = d_numBatched;
    // the types have already been checked
    int column = 0;
    batch.mols = static_cast<const arrow::BinaryArray *>(
        recordBatch->column(column++).get());
    batch.fps = nullptr;
    if (hasFingerprints(d_options)) {
      batch.fps = static_cast<const arrow::FixedSizeBinaryArray *>(
          recordBatch->column(column++).get());
    }
    while (column < recordBatch->num_columns()) {
      batch.keys.push_back(static_cast<const arrow::StringArray *>(
          recordBatch->column(column++).get()));
    }
    batch.batch = std::move(recordBatch);
    d_batches.push_back(std::move(batch));
    d_numBatched += static_cast<unsigned int>(numRows);
  }

  std::shared_ptr<arrow::RecordBatch> pendingToBatch() const {
    const auto numRows = static_cast<int64_t>(d_pending.mols.size());
    arrow::ArrayVector columns;

    auto addColumn = [&columns](arrow::ArrayBuilder &builder) {
      columns.push_back(check(builder.Finish()));
    };
    auto addMols = [&](auto &&builder) {
      check(builder.AppendValues(d_pending.mols));
      addColumn(builder);
    };
    if (d_options.molFormat == Options::MolFormat::Pickle) {
      addMols(arrow::BinaryBuilder());
    } else {
      addMols(arrow::StringBuilder());
    }
    if (hasFingerprints(d_options)) {
      arrow::FixedSizeBinaryBuilder builder(d_schema->field(1)->type());
      check(builder.AppendValues(
          reinterpret_cast<const uint8_t *>(d_pending.fps.data()), numRows));
      addColumn(builder);
    }
    for (const auto &keys : d_pending.keys) {
      arrow::StringBuilder builder;
      check(builder.Reserve(numRows));
      for (const auto &key : keys) {
        check(key ? builder.Append(*key) : builder.AppendNull());
      }
      addColumn(builder);
    }
    return arrow::RecordBatch::Make(d_schema, numRows, std::move(columns));
  }

  void flush() {
    auto batch = pendingToBatch();
    // so that addBatch() doesn't count these rows twice
    Pending pending;
    pending.keys.resize(d_options.keyColumns.size());
    std::swap(d_pending, pending);
    addBatch(std::move(batch));
  }

  Options d_options;
  std::shared_ptr<arrow::Schema> d_schema;
  std::vector<Batch> d_batches;
  unsigned int d_numBatched = 0;  // number of rows in d_batches
  Pending d_pending;
};
}  // namespace detail

namespace {
using Store = detail::ArrowSubstructStore;

// ---------------------------
// Views of the store for use with the SubstructLibrary search code. They are
// never made available outside of this file and are only used for searching.
class ArrowMolHolder : public MolHolderBase {
 public:
  explicit ArrowMolHolder(std::shared_ptr<Store> store)
      : d_store(std::move(store)) {}
  unsigned int addMol(const ROMol &) override {
    throw ValueErrorException(
        "molecules must be added using ArrowSubstructLibrary");
  }
  boost::shared_ptr<ROMol> getMol(unsigned int idx) const override {
    return boost::shared_ptr<ROMol>(d_store->mol(idx).release());
  }
  unsigned int size() const override { return d_store->size(); }

 private:
  std::shared_ptr<Store> d_store;
};

// Base is either PatternHolder or TautomerPatternHolder. Deriving from those
// classes means that the search code recognizes the fingerprint type
template <class Base>
class ArrowFPHolder : public Base {
 public:
  explicit ArrowFPHolder(std::shared_ptr<Store> store)
      : Base(store->options().numBits), d_store(std::move(store)) {}
  unsigned int size() const override { return d_store->size(); }
  std::function<bool(unsigned int)> makeFilter(
      const ExplicitBitVect &query) const override {
    // convert the query once so that we can directly compare it to the stored
    // data without having to construct bit vectors
    return [store = d_store.get(),
            queryText = BitVectToBinaryText(query)](unsigned int idx) {
      return CalcBitmapAllProbeBitsMatch(
          reinterpret_cast<const unsigned char *>(queryText.data()),
          reinterpret_cast<const unsigned char *>(store->fpData(idx).data()),
          rdcast<unsigned int>(queryText.size()));
    };
  }

 private:
  std::shared_ptr<Store> d_store;
};

SubstructLibrary makeEngine(const std::shared_ptr<Store> &store) {
  boost::shared_ptr<MolHolderBase> mols(new ArrowMolHolder(store));
  boost::shared_ptr<FPHolderBase> fps;
  switch (store->options().fingerprintType) {
    case Options::FingerprintType::None:
      break;
    case Options::FingerprintType::Pattern:
      fps.reset(new ArrowFPHolder<PatternHolder>(store));
      break;
    case Options::FingerprintType::TautomerPattern:
      fps.reset(new ArrowFPHolder<TautomerPatternHolder>(store));
      break;
  }
  return SubstructLibrary(mols, fps);
}

size_t findKeyColumn(const Options &options, const std::string &column) {
  const auto &columns = options.keyColumns;
  if (column.empty() && !columns.empty()) {
    return 0;
  }
  const auto pos = std::find(columns.begin(), columns.end(), column);
  if (pos == columns.end()) {
    throw KeyErrorException(column);
  }
  return pos - columns.begin();
}

// ---------------------------
// I/O
using FileFormat = ArrowSubstructLibrary::FileFormat;

// Parquet files start (and end) with this
constexpr std::string_view parquetMagic = "PAR1";

arrow::Status writeParquet(
    const arrow::Table &table, const Options &options,
    const std::shared_ptr<arrow::io::OutputStream> &output) {
  parquet::WriterProperties::Builder builder;
  // not every build of Arrow supports every type of compression
  for (const auto codec :
       {arrow::Compression::ZSTD, arrow::Compression::SNAPPY}) {
    if (arrow::util::Codec::IsAvailable(codec)) {
      builder.compression(codec);
      break;
    }
  }
  // neither dictionaries nor min/max values are useful for these columns
  std::vector<std::string> columns{options.molColumn};
  if (hasFingerprints(options)) {
    columns.push_back(options.fingerprintColumn);
  }
  for (const auto &column : columns) {
    // n.b. a plain string would be split at any "."s in the name
    const auto path = std::make_shared<parquet::schema::ColumnPath>(
        std::vector<std::string>{column});
    builder.disable_dictionary(path);
    builder.disable_statistics(path);
  }
  // storing the Arrow schema ensures that we get the same column types back
  const auto arrowProperties =
      parquet::ArrowWriterProperties::Builder().store_schema()->build();
  return parquet::arrow::WriteTable(table, arrow::default_memory_pool(), output,
                                    parquet::DEFAULT_MAX_ROW_GROUP_LENGTH,
                                    builder.build(), arrowProperties);
}

arrow::Result<std::shared_ptr<arrow::Table>> readParquet(
    const std::shared_ptr<arrow::io::RandomAccessFile> &input) {
  ARROW_ASSIGN_OR_RAISE(auto reader, parquet::arrow::OpenFile(
                                         input, arrow::default_memory_pool()));
  reader->set_use_threads(true);
  return reader->ReadTable();
}

arrow::Result<std::shared_ptr<arrow::Table>> readIPCStream(
    const std::shared_ptr<arrow::io::InputStream> &input) {
  ARROW_ASSIGN_OR_RAISE(auto reader,
                        arrow::ipc::RecordBatchStreamReader::Open(input));
  return reader->ToTable();
}

arrow::Result<std::shared_ptr<arrow::Table>> readIPCFile(
    const std::shared_ptr<arrow::io::RandomAccessFile> &input) {
  ARROW_ASSIGN_OR_RAISE(auto reader,
                        arrow::ipc::RecordBatchFileReader::Open(input));
  return reader->ToTable();
}

std::shared_ptr<arrow::Table> tableFromString(const std::string &data) {
  // the arrays keep a reference to the buffer, so it needs to own its data
  auto input = std::make_shared<arrow::io::BufferReader>(
      arrow::Buffer::FromString(data));
  return check(data.starts_with(parquetMagic) ? readParquet(input)
                                              : readIPCStream(input));
}

std::shared_ptr<arrow::Table> tableFromFile(const std::string &filename,
                                            bool memoryMap) {
  auto file = checkFile(arrow::io::ReadableFile::Open(filename), filename);
  const auto start = checkFile(file->ReadAt(0, parquetMagic.size()), filename);
  if (std::string_view(*start) == parquetMagic) {
    return checkFile(readParquet(file), filename);
  }
  if (memoryMap) {
    return checkFile(
        readIPCFile(checkFile(arrow::io::MemoryMappedFile::Open(
                                  filename, arrow::io::FileMode::READ),
                              filename)),
        filename);
  }
  return checkFile(readIPCFile(file), filename);
}
}  // namespace

ArrowSubstructLibrary::ArrowSubstructLibrary(std::shared_ptr<Store> store)
    : d_store(std::move(store)), d_engine(makeEngine(d_store)) {}

ArrowSubstructLibrary::ArrowSubstructLibrary(const Options &options)
    : ArrowSubstructLibrary(std::make_shared<Store>(options)) {}

ArrowSubstructLibrary::ArrowSubstructLibrary(
    const std::shared_ptr<arrow::Table> &table)
    : ArrowSubstructLibrary(table,
                            optionsFromSchema(*checkTable(table)->schema())) {}

ArrowSubstructLibrary::ArrowSubstructLibrary(
    const std::shared_ptr<arrow::Table> &table, const Options &options)
    : ArrowSubstructLibrary(
          std::make_shared<Store>(*checkTable(table), options)) {}

ArrowSubstructLibrary::ArrowSubstructLibrary(const std::string &data)
    : ArrowSubstructLibrary(tableFromString(data)) {}

ArrowSubstructLibrary::ArrowSubstructLibrary(
    ArrowSubstructLibrary &&) noexcept = default;
ArrowSubstructLibrary &ArrowSubstructLibrary::operator=(
    ArrowSubstructLibrary &&) noexcept = default;
ArrowSubstructLibrary::~ArrowSubstructLibrary() = default;

ArrowSubstructLibrary ArrowSubstructLibrary::fromFile(
    const std::string &filename, bool memoryMap) {
  return ArrowSubstructLibrary(tableFromFile(filename, memoryMap));
}

unsigned int ArrowSubstructLibrary::addMol(const ROMol &mol) {
  return d_store->addMol(mol, d_engine.getFpHolder().get());
}

std::shared_ptr<RWMol> ArrowSubstructLibrary::getMol(unsigned int idx) const {
  return d_store->mol(idx);
}

std::shared_ptr<RWMol> ArrowSubstructLibrary::const_iterator::operator*()
    const {
  PRECONDITION(dp_store, "iterator does not belong to a library");
  if (d_idx < 0 || d_idx >= static_cast<difference_type>(dp_store->size())) {
    throw IndexErrorException(static_cast<int>(d_idx));
  }
  return dp_store->mol(static_cast<unsigned int>(d_idx));
}

std::string ArrowSubstructLibrary::getMolData(unsigned int idx) const {
  return std::string(d_store->molData(idx));
}

std::unique_ptr<ExplicitBitVect> ArrowSubstructLibrary::getFingerprint(
    unsigned int idx) const {
  if (!hasFingerprints(getOptions())) {
    throw ValueErrorException("library does not have fingerprints");
  }
  const std::string text(d_store->fpData(idx));
  auto res = std::make_unique<ExplicitBitVect>(getOptions().numBits);
  UpdateBitVectFromBinaryText(*res, text);
  return res;
}

std::optional<std::string> ArrowSubstructLibrary::getKey(
    unsigned int idx, const std::string &column) const {
  return d_store->key(idx, findKeyColumn(getOptions(), column));
}

std::vector<std::optional<std::string>> ArrowSubstructLibrary::getKeys(
    const std::vector<unsigned int> &indices, const std::string &column) const {
  const auto which = findKeyColumn(getOptions(), column);
  std::vector<std::optional<std::string>> res;
  res.reserve(indices.size());
  for (const auto idx : indices) {
    res.push_back(d_store->key(idx, which));
  }
  return res;
}

unsigned int ArrowSubstructLibrary::size() const { return d_store->size(); }

const Options &ArrowSubstructLibrary::getOptions() const {
  return d_store->options();
}

std::shared_ptr<arrow::Schema> ArrowSubstructLibrary::getSchema() const {
  return d_store->schema();
}

std::shared_ptr<arrow::Table> ArrowSubstructLibrary::getTable() const {
  return d_store->table();
}

void ArrowSubstructLibrary::writeFile(const std::string &filename,
                                      FileFormat format) const {
  const auto table = getTable();
  // The library may be using a memory map of the file which is being written.
  // Overwriting that would pull the rug out from under it, so write to a
  // temporary file and move that into place when finished.
  const auto tmpName = filename + ".tmp";
  auto output = checkFile(arrow::io::FileOutputStream::Open(tmpName), tmpName);
  auto write = [&]() -> arrow::Status {
    if (format == FileFormat::Parquet) {
      ARROW_RETURN_NOT_OK(writeParquet(*table, getOptions(), output));
    } else {
      ARROW_ASSIGN_OR_RAISE(
          auto writer, arrow::ipc::MakeFileWriter(output, table->schema()));
      ARROW_RETURN_NOT_OK(writer->WriteTable(*table));
      ARROW_RETURN_NOT_OK(writer->Close());
    }
    return output->Close();
  };
  std::string error;
  if (const auto status = write(); !status.ok()) {
    error = status.ToString();
  } else {
    std::error_code ec;
    std::filesystem::rename(tmpName, filename, ec);
    if (ec) {
      error = ec.message();
    }
  }
  if (!error.empty()) {
    std::error_code ec;
    std::filesystem::remove(tmpName, ec);
    throw BadFileException("Problems writing file " + filename + ": " + error);
  }
}

std::string ArrowSubstructLibrary::serialize(FileFormat format) const {
  const auto table = getTable();
  auto output = check(arrow::io::BufferOutputStream::Create());
  if (format == FileFormat::Parquet) {
    check(writeParquet(*table, getOptions(), output));
  } else {
    auto writer = check(arrow::ipc::MakeStreamWriter(output, table->schema()));
    check(writer->WriteTable(*table));
    check(writer->Close());
  }
  return check(output->Finish())->ToString();
}

}  // namespace RDKit
