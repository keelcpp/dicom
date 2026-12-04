#pragma once

#include "keel/array.h"
#include "keel/core.h"
#include "keel/optional.h"
#include "keel/ref.h"
#include "keel/result.h"
#include "keel/string.h"

namespace keel::dicom {

struct Tag {
    u16 group = 0u;
    u16 element = 0u;

    [[nodiscard]] constexpr u32 packed() const noexcept {
        return (as<u32>(group) << 16u) | as<u32>(element);
    }

    [[nodiscard]] constexpr bool is_file_meta() const noexcept { return group == 0x0002u; }

    [[nodiscard]] constexpr bool is_private() const noexcept {
        return (group & 1u) != 0u && group > 0x0008u;
    }

    [[nodiscard]] constexpr bool operator==(const Tag& other) const noexcept {
        return group == other.group && element == other.element;
    }

    [[nodiscard]] constexpr bool operator!=(const Tag& other) const noexcept {
        return !(*this == other);
    }

    [[nodiscard]] constexpr bool operator<(const Tag& other) const noexcept {
        return packed() < other.packed();
    }
};

enum class Vr : u8 {
    Unknown = 0,
    Ae,
    As,
    At,
    Cs,
    Da,
    Ds,
    Dt,
    Fl,
    Fd,
    Is,
    Lo,
    Lt,
    Ob,
    Od,
    Of,
    Ol,
    Ov,
    Ow,
    Pn,
    Sh,
    Sl,
    Sq,
    Ss,
    St,
    Sv,
    Tm,
    Uc,
    Ui,
    Ul,
    Un,
    Ur,
    Us,
    Ut,
    Uv,
};

[[nodiscard]] Vr vr_from_chars(char c0, char c1) noexcept;
[[nodiscard]] StringRef vr_to_string(Vr vr) noexcept;
[[nodiscard]] bool vr_uses_explicit_32bit_length(Vr vr) noexcept;
[[nodiscard]] bool vr_is_string(Vr vr) noexcept;

enum class TransferSyntax : u8 {
    ImplicitVrLittleEndian = 0,
    ExplicitVrLittleEndian,
    DeflatedExplicitVrLittleEndian,
    ExplicitVrBigEndian,
    RleLossless,
    JpegBaseline,
    EncapsulatedOther,
};

[[nodiscard]] TransferSyntax transfer_syntax_from_uid(StringRef uid) noexcept;
[[nodiscard]] StringRef transfer_syntax_uid(TransferSyntax ts) noexcept;
[[nodiscard]] bool transfer_syntax_is_encapsulated(TransferSyntax ts) noexcept;

struct TagDictEntry {
    Tag tag{};
    Vr default_vr = Vr::Unknown;
    StringRef keyword{};
};

[[nodiscard]] const TagDictEntry* lookup_tag(Tag tag) noexcept;
[[nodiscard]] const TagDictEntry* lookup_keyword(StringRef keyword) noexcept;

struct Dataset;

struct DataElement {
    Tag tag{};
    Vr vr = Vr::Unknown;
    bool big_endian = false;
    usize raw_length = 0u;
    Array<u8> value{};
    Array<Array<u8>> fragments{};

    DataElement() noexcept = default;
    explicit DataElement(Allocator* alloc) noexcept
        : value(alloc), fragments(alloc), m_alloc(alloc) {}

    DataElement(const DataElement&) = delete;
    DataElement& operator=(const DataElement&) = delete;

    DataElement(DataElement&& other) noexcept;
    DataElement& operator=(DataElement&& other) noexcept;
    ~DataElement() noexcept;

    [[nodiscard]] ArrayRef<Dataset> items() const noexcept;
    [[nodiscard]] Array<Dataset>& ensure_items();

private:
    Array<Dataset>* m_items = nullptr;
    Allocator* m_alloc = nullptr;
};

struct Dataset {
    Array<DataElement> elements{};

    Dataset() noexcept = default;
    explicit Dataset(Allocator* alloc) noexcept : elements(alloc) {}

    [[nodiscard]] bool empty() const noexcept { return elements.empty(); }
    [[nodiscard]] const DataElement* find(Tag tag) const noexcept;
    [[nodiscard]] DataElement* find_mut(Tag tag) noexcept;

    [[nodiscard]] Optional<String> get_string(Tag tag, Allocator* alloc = nullptr) const;
    [[nodiscard]] Optional<u32> get_u32(Tag tag) const noexcept;
    [[nodiscard]] Optional<i32> get_i32(Tag tag) const noexcept;
    [[nodiscard]] Optional<f64> get_f64(Tag tag) const noexcept;
    [[nodiscard]] Array<f64> get_f64_array(Tag tag, Allocator* alloc = nullptr) const;
};

[[nodiscard]] String element_to_string(const DataElement& elem, Allocator* alloc = nullptr);
[[nodiscard]] Array<f64> element_to_f64_array(const DataElement& elem, Allocator* alloc = nullptr);

enum class SampleFormat : u8 {
    U8 = 0,
    I8,
    U16,
    I16,
    U32,
    I32,
};

[[nodiscard]] constexpr usize sample_format_byte_size(SampleFormat fmt) noexcept {
    switch (fmt) {
        case SampleFormat::U8:
        case SampleFormat::I8:
            return 1u;
        case SampleFormat::U16:
        case SampleFormat::I16:
            return 2u;
        case SampleFormat::U32:
        case SampleFormat::I32:
            return 4u;
    }
    return 1u;
}

// Row-major interleaved per-frame buffer:
// sample (frame, r, c, ch) resides at `((frame * rows + r) * cols + c) * samples_per_pixel + ch`
// in native host endianness.
struct PixelBuffer {
    u32 rows = 0u;
    u32 cols = 0u;
    u16 samples_per_pixel = 0u;
    u32 frames = 0u;
    u16 bits_allocated = 0u;
    u16 bits_stored = 0u;
    SampleFormat sample_format = SampleFormat::U8;
    Array<u8> data{};

    PixelBuffer() noexcept = default;
    explicit PixelBuffer(Allocator* alloc) noexcept : data(alloc) {}

    [[nodiscard]] bool empty() const noexcept {
        return rows == 0u || cols == 0u || samples_per_pixel == 0u || frames == 0u || data.empty();
    }
};

struct ReadOptions {
    bool retain_pixel_data = true;
    usize max_bytes = 1024ULL * 1024ULL * 1024ULL;
    usize max_sequence_depth = 16u;
};

struct Document {
    bool has_preamble = true;
    usize file_size = 0u;
    TransferSyntax transfer_syntax = TransferSyntax::ExplicitVrLittleEndian;
    Dataset meta{};
    Dataset dataset{};

    Document() noexcept = default;
    explicit Document(Allocator* alloc) noexcept : meta(alloc), dataset(alloc) {}
};

// Format detection (supports both Part 10 'DICM' preamble and legacy ACR-NEMA headers).
[[nodiscard]] bool is_dicom_bytes(ByteRef bytes) noexcept;
[[nodiscard]] bool is_dicom_file(StringRef path) noexcept;

// Dataset & metadata parsing.
[[nodiscard]] Result<Document> parse_dicom(
    ByteRef bytes, const ReadOptions& opts = {}, Allocator* alloc = nullptr);
[[nodiscard]] Result<Document> read_dicom_info(StringRef path, Allocator* alloc = nullptr);

// Pixel extraction & decoding.
[[nodiscard]] Result<PixelBuffer> decode_dicom_pixels(
    const Document& doc, Allocator* alloc = nullptr);
[[nodiscard]] Result<PixelBuffer> decode_dicom_pixels(
    ByteRef bytes, Allocator* alloc = nullptr);
[[nodiscard]] Result<PixelBuffer> read_dicom_pixels(
    StringRef path, Allocator* alloc = nullptr);

struct WriteOptions {
    StringRef modality = "OT";
    StringRef photometric_interpretation{};
    StringRef sop_class_uid = "1.2.840.10008.5.1.4.1.1.7";
    StringRef sop_instance_uid{};
    StringRef study_instance_uid{};
    StringRef series_instance_uid{};
    StringRef patient_name{};
    StringRef patient_id{};
    StringRef study_description{};
    StringRef series_description{};
    u16 bits_stored = 0u;
    f64 pixel_spacing_row = 0.0;
    f64 pixel_spacing_col = 0.0;
    bool has_rescale = false;
    f64 rescale_slope = 1.0;
    f64 rescale_intercept = 0.0;
    bool has_window = false;
    f64 window_center = 0.0;
    f64 window_width = 0.0;
    ArrayRef<DataElement> extra_elements{};
};

// Part 10 Explicit VR Little Endian encoding & file writing.
[[nodiscard]] Result<Array<u8>> encode_dicom(
    const PixelBuffer& pixels, const WriteOptions& opts = {}, Allocator* alloc = nullptr);
[[nodiscard]] Error write_dicom(
    StringRef path, const PixelBuffer& pixels, const WriteOptions& opts = {}, Allocator* alloc = nullptr);

// Generates a globally unique DICOM UID under `2.25.<128-bit CSPRNG decimal>` (PS3.5 §B.2, <= 44 chars).
[[nodiscard]] String generate_uid(Allocator* alloc = nullptr);

} // namespace keel::dicom
