#include "keel/dicom.h"

#include "keel/algo.h"
#include "keel/arena.h"
#include "keel/bits.h"
#include "keel/compress/deflate.h"
#include "keel/fs.h"
#include "keel/imagefile.h"
#include "keel/io.h"
#include "keel/math.h"
#include "keel/memory.h"
#include "keel/number.h"
#include "keel/os_random.h"

namespace keel::dicom {

namespace {

constexpr u32 kUndefinedLength = 0xFFFFFFFFu;

constexpr u16 read_u16_le(const u8* p) noexcept {
    return as<u16>(as<u16>(p[0]) | (as<u16>(p[1]) << 8u));
}

constexpr u16 read_u16_be(const u8* p) noexcept {
    return as<u16>((as<u16>(p[0]) << 8u) | as<u16>(p[1]));
}

constexpr u32 read_u32_le(const u8* p) noexcept {
    return as<u32>(p[0]) | (as<u32>(p[1]) << 8u) | (as<u32>(p[2]) << 16u) | (as<u32>(p[3]) << 24u);
}

constexpr u32 read_u32_be(const u8* p) noexcept {
    return (as<u32>(p[0]) << 24u) | (as<u32>(p[1]) << 16u) | (as<u32>(p[2]) << 8u) | as<u32>(p[3]);
}

constexpr u64 read_u64_le(const u8* p) noexcept {
    return as<u64>(read_u32_le(p)) | (as<u64>(read_u32_le(p + 4u)) << 32u);
}

constexpr u64 read_u64_be(const u8* p) noexcept {
    return (as<u64>(read_u32_be(p)) << 32u) | as<u64>(read_u32_be(p + 4u));
}

inline u16 read_u16(const u8* p, bool be) noexcept { return be ? read_u16_be(p) : read_u16_le(p); }
inline u32 read_u32(const u8* p, bool be) noexcept { return be ? read_u32_be(p) : read_u32_le(p); }
inline u64 read_u64(const u8* p, bool be) noexcept { return be ? read_u64_be(p) : read_u64_le(p); }

inline void write_u16_le(Array<u8>& dst, u16 v) {
    const u8 b[2] = {as<u8>(v & 0xFFu), as<u8>((v >> 8u) & 0xFFu)};
    dst.append(ByteRef(b, 2u));
}

inline void write_u32_le(Array<u8>& dst, u32 v) {
    const u8 b[4] = {
        as<u8>(v & 0xFFu),
        as<u8>((v >> 8u) & 0xFFu),
        as<u8>((v >> 16u) & 0xFFu),
        as<u8>((v >> 24u) & 0xFFu),
    };
    dst.append(ByteRef(b, 4u));
}

StringRef trim_dicom_string(ByteRef bytes, Vr vr) noexcept {
    usize start = 0u;
    usize end = bytes.size();
    while (end > start && (bytes[end - 1u] == 0u || (vr != Vr::Ui && bytes[end - 1u] == as<u8>(' ')))) {
        --end;
    }
    if (vr == Vr::Ds || vr == Vr::Is || vr == Vr::Cs || vr == Vr::Sh || vr == Vr::Lo || vr == Vr::Ae || vr == Vr::Ui) {
        while (start < end && (bytes[start] == as<u8>(' ') || bytes[start] == 0u)) {
            ++start;
        }
    }
    return StringRef(reinterpret_cast<const char*>(bytes.data() + start), end - start);
}

bool looks_like_legacy_acr_nema(ByteRef bytes, usize total_file_size) noexcept {
    if (bytes.size() < 8u) {
        return false;
    }
    const u16 g = read_u16_le(bytes.data());
    const u16 e = read_u16_le(bytes.data() + 2u);
    if (g != 0x0008u) {
        return false;
    }
    if (e != 0x0000u && e != 0x0001u && e != 0x0005u && e != 0x0008u &&
        e != 0x0010u && e != 0x0012u && e != 0x0016u && e != 0x0018u &&
        e != 0x0020u && e != 0x0060u) {
        return false;
    }
    const Vr evr = vr_from_chars(as<char>(bytes[4]), as<char>(bytes[5]));
    if (evr != Vr::Unknown) {
        if (vr_uses_explicit_32bit_length(evr)) {
            if (bytes.size() < 12u) {
                return false;
            }
            const u32 len = read_u32_le(bytes.data() + 8u);
            return len == kUndefinedLength || as<usize>(len) <= total_file_size;
        }
        const u16 len16 = read_u16_le(bytes.data() + 6u);
        return as<usize>(len16) <= total_file_size;
    }
    const u32 len32 = read_u32_le(bytes.data() + 4u);
    return len32 <= 4096u && as<usize>(len32) <= total_file_size;
}

struct ParseContext {
    const u8* data = nullptr;
    usize size = 0u;
    bool explicit_vr = true;
    bool big_endian = false;
    bool retain_pixel_data = true;
    usize max_depth = 16u;
    Allocator* alloc = nullptr;
};

Error parse_dataset_range(const ParseContext& ctx, usize& pos, usize limit,
                          bool stop_on_item_delim, usize depth, Dataset& out_ds);

void parse_encapsulated_fragments(const ParseContext& ctx, usize& pos, usize limit,
                                  Array<Array<u8>>& out_fragments) {
    // First item is the Basic Offset Table (may be empty).
    bool first_item = true;
    while (pos + 8u <= limit) {
        const u16 g = read_u16(ctx.data + pos, ctx.big_endian);
        const u16 e = read_u16(ctx.data + pos + 2u, ctx.big_endian);
        const u32 item_len = read_u32(ctx.data + pos + 4u, ctx.big_endian);
        pos += 8u;
        if (g == 0xFFFEu && e == 0xE0DDu) {
            break;
        }
        if (g != 0xFFFEu || e != 0xE000u) {
            break;
        }
        if (item_len == kUndefinedLength || pos + as<usize>(item_len) > limit) {
            pos = limit;
            break;
        }
        if (!first_item && ctx.retain_pixel_data) {
            Array<u8> frag(ctx.alloc);
            if (item_len > 0u) {
                frag.append(ByteRef(ctx.data + pos, as<usize>(item_len)));
            }
            out_fragments.push_back(keel::move(frag));
        }
        first_item = false;
        pos += as<usize>(item_len);
    }
}

Error parse_sequence_items(const ParseContext& ctx, usize& pos, usize seq_limit,
                           bool undefined_seq_len, usize depth, Array<Dataset>& out_items) {
    if (depth >= ctx.max_depth) {
        return Error{ErrorCode::OutOfRange, 0};
    }
    while (pos + 8u <= seq_limit) {
        const u16 g = read_u16(ctx.data + pos, ctx.big_endian);
        const u16 e = read_u16(ctx.data + pos + 2u, ctx.big_endian);
        const u32 item_len = read_u32(ctx.data + pos + 4u, ctx.big_endian);
        pos += 8u;
        if (g == 0xFFFEu && e == 0xE0DDu) {
            // Sequence Delimitation Item
            break;
        }
        if (g != 0xFFFEu || e != 0xE000u) {
            // Unexpected tag inside sequence; rewind header if delimited by explicit length.
            if (!undefined_seq_len) {
                pos = seq_limit;
            }
            break;
        }
        Dataset item_ds(ctx.alloc);
        if (item_len == kUndefinedLength) {
            KEEL_TRY(parse_dataset_range(ctx, pos, seq_limit, true, depth + 1u, item_ds));
        } else {
            const usize clamped_end = (pos + as<usize>(item_len) <= seq_limit)
                                          ? (pos + as<usize>(item_len))
                                          : seq_limit;
            KEEL_TRY(parse_dataset_range(ctx, pos, clamped_end, false, depth + 1u, item_ds));
            pos = clamped_end;
        }
        out_items.push_back(keel::move(item_ds));
    }
    if (!undefined_seq_len) {
        pos = seq_limit;
    }
    return Error::ok();
}

Error parse_dataset_range(const ParseContext& ctx, usize& pos, usize limit,
                          bool stop_on_item_delim, usize depth, Dataset& out_ds) {
    while (pos + 4u <= limit) {
        const u16 g = read_u16(ctx.data + pos, ctx.big_endian);
        const u16 e = read_u16(ctx.data + pos + 2u, ctx.big_endian);
        if (g == 0u && e == 0u) {
            pos = limit;
            break;
        }
        if (g == 0xFFFEu) {
            if (pos + 8u > limit) {
                pos = limit;
                break;
            }
            pos += 8u;
            if (e == 0xE00Du && stop_on_item_delim) {
                break;
            }
            if (e == 0xE0DDu) {
                break;
            }
            continue;
        }

        pos += 4u;
        const Tag tag{g, e};
        Vr vr = Vr::Unknown;
        u32 val_len = 0u;

        if (ctx.explicit_vr) {
            if (pos + 4u > limit) {
                pos = limit;
                break;
            }
            vr = vr_from_chars(as<char>(ctx.data[pos]), as<char>(ctx.data[pos + 1u]));
            if (vr != Vr::Unknown) {
                if (vr_uses_explicit_32bit_length(vr)) {
                    if (pos + 8u > limit) {
                        pos = limit;
                        break;
                    }
                    val_len = read_u32(ctx.data + pos + 4u, ctx.big_endian);
                    pos += 8u;
                } else {
                    val_len = as<u32>(read_u16(ctx.data + pos + 2u, ctx.big_endian));
                    pos += 4u;
                }
            } else {
                // Non-conformant implicit element inside an Explicit VR stream
                // (e.g. DataSetTrailingPadding FFFC,FFFC with NUL VR bytes).
                const TagDictEntry* entry = lookup_tag(tag);
                vr = entry ? entry->default_vr : Vr::Un;
                val_len = read_u32(ctx.data + pos, ctx.big_endian);
                pos += 4u;
                if (val_len != kUndefinedLength && pos + as<usize>(val_len) > limit) {
                    pos = limit;
                    break;
                }
            }
        } else {
            if (pos + 4u > limit) {
                pos = limit;
                break;
            }
            const TagDictEntry* entry = lookup_tag(tag);
            if (entry) {
                vr = entry->default_vr;
            } else if (tag == Tag{0x7FE0u, 0x0010u}) {
                vr = Vr::Ow;
            } else {
                vr = Vr::Un;
            }
            val_len = read_u32_le(ctx.data + pos);
            pos += 4u;
        }

        DataElement elem(ctx.alloc);
        elem.tag = tag;
        elem.vr = vr;
        elem.big_endian = ctx.big_endian;

        if (tag == Tag{0x7FE0u, 0x0010u} && val_len == kUndefinedLength) {
            parse_encapsulated_fragments(ctx, pos, limit, elem.fragments);
            out_ds.elements.push_back(keel::move(elem));
            continue;
        }

        if (vr == Vr::Sq || val_len == kUndefinedLength) {
            elem.vr = Vr::Sq;
            Array<Dataset>& sq_items = elem.ensure_items();
            if (val_len == kUndefinedLength) {
                KEEL_TRY(parse_sequence_items(ctx, pos, limit, true, depth, sq_items));
            } else {
                if (pos + as<usize>(val_len) > limit) {
                    pos = limit;
                    break;
                }
                const usize sq_end = pos + as<usize>(val_len);
                KEEL_TRY(parse_sequence_items(ctx, pos, sq_end, false, depth, sq_items));
                pos = sq_end;
            }
            out_ds.elements.push_back(keel::move(elem));
            continue;
        }

        const usize len_sz = as<usize>(val_len);
        if (pos + len_sz > limit) {
            if (tag == Tag{0xFFFCu, 0xFFFCu}) {
                pos = limit;
                break;
            }
            const usize avail = limit - pos;
            elem.raw_length = avail;
            if (avail > 0u && (tag != Tag{0x7FE0u, 0x0010u} || ctx.retain_pixel_data)) {
                elem.value.resize(avail);
                mem_copy(elem.value.data(), ctx.data + pos, avail);
            }
            out_ds.elements.push_back(keel::move(elem));
            pos = limit;
            break;
        }

        elem.raw_length = len_sz;
        if (len_sz > 0u && (tag != Tag{0x7FE0u, 0x0010u} || ctx.retain_pixel_data)) {
            elem.value.resize(len_sz);
            mem_copy(elem.value.data(), ctx.data + pos, len_sz);
        }
        pos += len_sz;
        out_ds.elements.push_back(keel::move(elem));
    }
    return Error::ok();
}

// Decode a single DICOM PS3.5 Annex G RLE Lossless frame into native-endian interleaved pixels.
Error decode_rle_frame(ByteRef rle, u32 rows, u32 cols, u16 spp, u16 bytes_per_sample,
                       MutByteRef dst_frame, Allocator* scratch_alloc) {
    if (rle.size() < 64u) {
        return Error{ErrorCode::InvalidData, 0};
    }
    const u32 num_segments = read_u32_le(rle.data());
    const u32 expected_segments = as<u32>(spp) * as<u32>(bytes_per_sample);
    if (num_segments == 0u || num_segments > 15u || num_segments < expected_segments) {
        return Error{ErrorCode::InvalidData, 0};
    }
    const usize plane_pixels = as<usize>(rows) * as<usize>(cols);
    Array<u8> seg_buf(scratch_alloc);
    seg_buf.resize(plane_pixels);

    u8* dst = dst_frame.data();
    fill(dst, dst + dst_frame.size(), u8{0u});

    for (u32 s = 0u; s < expected_segments; ++s) {
        const u32 seg_off = read_u32_le(rle.data() + as<usize>(s + 1u) * 4u);
        const u32 next_off = (s + 1u < num_segments)
                                 ? read_u32_le(rle.data() + as<usize>(s + 2u) * 4u)
                                 : as<u32>(rle.size());
        if (as<usize>(seg_off) > rle.size() || next_off < seg_off || as<usize>(next_off) > rle.size()) {
            return Error{ErrorCode::InvalidData, 0};
        }
        usize in_pos = as<usize>(seg_off);
        const usize in_end = as<usize>(next_off);
        usize out_pos = 0u;
        while (in_pos < in_end && out_pos < plane_pixels) {
            const i8 n = as<i8>(rle[in_pos++]);
            if (n >= 0) {
                const usize count = as<usize>(n) + 1u;
                if (in_pos + count > in_end) {
                    return Error{ErrorCode::InvalidData, 0};
                }
                const usize copy_cnt = min(count, plane_pixels - out_pos);
                mem_copy(seg_buf.data() + out_pos, rle.data() + in_pos, copy_cnt);
                in_pos += count;
                out_pos += copy_cnt;
            } else if (n != -128) {
                const usize count = as<usize>(as<i32>(-as<i32>(n)) + 1);
                if (in_pos >= in_end) {
                    return Error{ErrorCode::InvalidData, 0};
                }
                const u8 val = rle[in_pos++];
                const usize fill_cnt = min(count, plane_pixels - out_pos);
                fill(seg_buf.data() + out_pos, seg_buf.data() + out_pos + fill_cnt, val);
                out_pos += fill_cnt;
            }
        }
        // DICOM RLE stores MSB segment first for each sample channel.
        const u32 ch = s / as<u32>(bytes_per_sample);
        const u32 byte_in_sample_msb = s % as<u32>(bytes_per_sample);
        const usize le_byte_idx = as<usize>(bytes_per_sample - 1u - byte_in_sample_msb);
        const usize pixel_stride = as<usize>(spp) * as<usize>(bytes_per_sample);
        const usize base_off = as<usize>(ch) * as<usize>(bytes_per_sample) + le_byte_idx;
        for (usize p = 0u; p < plane_pixels; ++p) {
            dst[p * pixel_stride + base_off] = seg_buf[p];
        }
    }
    return Error::ok();
}

void apply_signed_bit_extension(MutByteRef buf, SampleFormat fmt, u16 bits_allocated,
                                u16 bits_stored, u16 high_bit) noexcept {
    if (bits_stored == 0u || bits_stored >= bits_allocated) {
        return;
    }
    if (fmt == SampleFormat::I16 && bits_allocated == 16u && high_bit < 16u && bits_stored <= 16u) {
        const u16 shift_down = (high_bit + 1u >= bits_stored) ? as<u16>(high_bit + 1u - bits_stored) : u16{0u};
        const u16 sign_bit = as<u16>(1u << (bits_stored - 1u));
        const u16 mask = as<u16>((u32{1u} << bits_stored) - 1u);
        const usize count = buf.size() / 2u;
        u8* p = buf.data();
        for (usize i = 0u; i < count; ++i) {
            u16 raw = as<u16>((as<u16>(read_u16_le(p + i * 2u)) >> shift_down) & mask);
            if ((raw & sign_bit) != 0u) {
                raw = as<u16>(raw | as<u16>(~mask));
            }
            p[i * 2u] = as<u8>(raw & 0xFFu);
            p[i * 2u + 1u] = as<u8>((raw >> 8u) & 0xFFu);
        }
    } else if (fmt == SampleFormat::I32 && bits_allocated == 32u && high_bit < 32u && bits_stored < 32u) {
        const u16 shift_down = (high_bit + 1u >= bits_stored) ? as<u16>(high_bit + 1u - bits_stored) : u16{0u};
        const u32 sign_bit = u32{1u} << (bits_stored - 1u);
        const u32 mask = (u32{1u} << bits_stored) - 1u;
        const usize count = buf.size() / 4u;
        u8* p = buf.data();
        for (usize i = 0u; i < count; ++i) {
            u32 raw = (read_u32_le(p + i * 4u) >> shift_down) & mask;
            if ((raw & sign_bit) != 0u) {
                raw |= ~mask;
            }
            p[i * 4u] = as<u8>(raw & 0xFFu);
            p[i * 4u + 1u] = as<u8>((raw >> 8u) & 0xFFu);
            p[i * 4u + 2u] = as<u8>((raw >> 16u) & 0xFFu);
            p[i * 4u + 3u] = as<u8>((raw >> 24u) & 0xFFu);
        }
    }
}

void append_explicit_element(Array<u8>& out, Tag tag, Vr vr, ByteRef val) {
    write_u16_le(out, tag.group);
    write_u16_le(out, tag.element);
    const StringRef vrs = vr_to_string(vr);
    out.push_back(as<u8>(vrs[0]));
    out.push_back(as<u8>(vrs[1]));

    const bool need_pad = (val.size() & 1u) != 0u;
    const u8 pad_byte = (vr == Vr::Ui || vr == Vr::Ob) ? u8{0u} : as<u8>(' ');
    const usize padded_len = val.size() + (need_pad ? 1u : 0u);

    if (vr_uses_explicit_32bit_length(vr)) {
        write_u16_le(out, 0u);
        write_u32_le(out, as<u32>(padded_len));
    } else {
        write_u16_le(out, as<u16>(padded_len));
    }
    if (!val.empty()) {
        out.append(val);
    }
    if (need_pad) {
        out.push_back(pad_byte);
    }
}

void append_string_element(Array<u8>& out, Tag tag, Vr vr, StringRef s) {
    append_explicit_element(
        out, tag, vr, ByteRef(reinterpret_cast<const u8*>(s.data()), s.size()));
}

void append_u16_element(Array<u8>& out, Tag tag, u16 v) {
    const u8 b[2] = {as<u8>(v & 0xFFu), as<u8>((v >> 8u) & 0xFFu)};
    append_explicit_element(out, tag, Vr::Us, ByteRef(b, 2u));
}

void append_u32_element(Array<u8>& out, Tag tag, u32 v) {
    const u8 b[4] = {
        as<u8>(v & 0xFFu),
        as<u8>((v >> 8u) & 0xFFu),
        as<u8>((v >> 16u) & 0xFFu),
        as<u8>((v >> 24u) & 0xFFu),
    };
    append_explicit_element(out, tag, Vr::Ul, ByteRef(b, 4u));
}

void append_ds_pair(Array<u8>& out, Tag tag, f64 a, f64 b) {
    char ba[64];
    char bb[64];
    const StringRef sa = format_f64_general_to(a, 12, MutStringRef(ba, sizeof(ba)));
    const StringRef sb = format_f64_general_to(b, 12, MutStringRef(bb, sizeof(bb)));
    SmallString<140> joined;
    joined.append(sa);
    joined.push_back('\\');
    joined.append(sb);
    append_string_element(out, tag, Vr::Ds, joined.as_ref());
}

} // namespace

DataElement::DataElement(DataElement&& other) noexcept
    : tag(other.tag),
      vr(other.vr),
      big_endian(other.big_endian),
      raw_length(other.raw_length),
      value(keel::move(other.value)),
      fragments(keel::move(other.fragments)),
      m_items(other.m_items),
      m_alloc(other.m_alloc) {
    other.m_items = nullptr;
}

DataElement& DataElement::operator=(DataElement&& other) noexcept {
    if (this != &other) {
        if (m_items) {
            Allocator* a = m_alloc ? m_alloc : default_allocator();
            a->destroy(m_items);
        }
        tag = other.tag;
        vr = other.vr;
        big_endian = other.big_endian;
        raw_length = other.raw_length;
        value = keel::move(other.value);
        fragments = keel::move(other.fragments);
        m_items = other.m_items;
        m_alloc = other.m_alloc;
        other.m_items = nullptr;
    }
    return *this;
}

DataElement::~DataElement() noexcept {
    if (m_items) {
        Allocator* a = m_alloc ? m_alloc : default_allocator();
        a->destroy(m_items);
        m_items = nullptr;
    }
}

ArrayRef<Dataset> DataElement::items() const noexcept {
    return m_items ? m_items->as_ref() : ArrayRef<Dataset>{};
}

Array<Dataset>& DataElement::ensure_items() {
    if (!m_items) {
        Allocator* a = m_alloc ? m_alloc : default_allocator();
        m_items = a->create<Array<Dataset>>(a);
    }
    return *m_items;
}

TransferSyntax transfer_syntax_from_uid(StringRef uid) noexcept {
    while (!uid.empty() && (uid.back() == '\0' || uid.back() == ' ')) {
        uid = uid.substr(0u, uid.size() - 1u);
    }
    if (uid.empty() || uid == "1.2.840.10008.1.2.1") {
        return TransferSyntax::ExplicitVrLittleEndian;
    }
    if (uid == "1.2.840.10008.1.2") {
        return TransferSyntax::ImplicitVrLittleEndian;
    }
    if (uid == "1.2.840.10008.1.2.1.99") {
        return TransferSyntax::DeflatedExplicitVrLittleEndian;
    }
    if (uid == "1.2.840.10008.1.2.2") {
        return TransferSyntax::ExplicitVrBigEndian;
    }
    if (uid == "1.2.840.10008.1.2.5") {
        return TransferSyntax::RleLossless;
    }
    if (uid == "1.2.840.10008.1.2.4.50" || uid == "1.2.840.10008.1.2.4.51" ||
        uid == "1.2.840.10008.1.2.4.57" || uid == "1.2.840.10008.1.2.4.70") {
        return TransferSyntax::JpegBaseline;
    }
    return TransferSyntax::EncapsulatedOther;
}

StringRef transfer_syntax_uid(TransferSyntax ts) noexcept {
    switch (ts) {
        case TransferSyntax::ImplicitVrLittleEndian:         return "1.2.840.10008.1.2";
        case TransferSyntax::ExplicitVrLittleEndian:         return "1.2.840.10008.1.2.1";
        case TransferSyntax::DeflatedExplicitVrLittleEndian: return "1.2.840.10008.1.2.1.99";
        case TransferSyntax::ExplicitVrBigEndian:            return "1.2.840.10008.1.2.2";
        case TransferSyntax::RleLossless:                    return "1.2.840.10008.1.2.5";
        case TransferSyntax::JpegBaseline:                   return "1.2.840.10008.1.2.4.50";
        case TransferSyntax::EncapsulatedOther:              return "1.2.840.10008.1.2.4.90";
    }
    return "1.2.840.10008.1.2.1";
}

bool transfer_syntax_is_encapsulated(TransferSyntax ts) noexcept {
    return ts == TransferSyntax::RleLossless || ts == TransferSyntax::JpegBaseline ||
           ts == TransferSyntax::EncapsulatedOther;
}

String element_to_string(const DataElement& elem, Allocator* alloc) {
    const StringRef s = trim_dicom_string(elem.value.as_ref(), elem.vr);
    return String::from(s, alloc);
}

Array<f64> element_to_f64_array(const DataElement& elem, Allocator* alloc) {
    Array<f64> out(alloc);
    const ByteRef b = elem.value.as_ref();
    const bool be = elem.big_endian;
    switch (elem.vr) {
        case Vr::Us: {
            const usize n = b.size() / 2u;
            out.resize(n);
            for (usize i = 0u; i < n; ++i) {
                out[i] = as<f64>(read_u16(b.data() + i * 2u, be));
            }
            return out;
        }
        case Vr::Ss: {
            const usize n = b.size() / 2u;
            out.resize(n);
            for (usize i = 0u; i < n; ++i) {
                out[i] = as<f64>(as<i16>(read_u16(b.data() + i * 2u, be)));
            }
            return out;
        }
        case Vr::Ul:
        case Vr::At: {
            const usize n = b.size() / 4u;
            out.resize(n);
            for (usize i = 0u; i < n; ++i) {
                if (elem.vr == Vr::At) {
                    const u16 g = read_u16(b.data() + i * 4u, be);
                    const u16 e = read_u16(b.data() + i * 4u + 2u, be);
                    out[i] = as<f64>((as<u32>(g) << 16u) | as<u32>(e));
                } else {
                    out[i] = as<f64>(read_u32(b.data() + i * 4u, be));
                }
            }
            return out;
        }
        case Vr::Sl: {
            const usize n = b.size() / 4u;
            out.resize(n);
            for (usize i = 0u; i < n; ++i) {
                out[i] = as<f64>(as<i32>(read_u32(b.data() + i * 4u, be)));
            }
            return out;
        }
        case Vr::Uv: {
            const usize n = b.size() / 8u;
            out.resize(n);
            for (usize i = 0u; i < n; ++i) {
                out[i] = as<f64>(read_u64(b.data() + i * 8u, be));
            }
            return out;
        }
        case Vr::Sv: {
            const usize n = b.size() / 8u;
            out.resize(n);
            for (usize i = 0u; i < n; ++i) {
                out[i] = as<f64>(as<i64>(read_u64(b.data() + i * 8u, be)));
            }
            return out;
        }
        case Vr::Fl:
        case Vr::Of: {
            const usize n = b.size() / 4u;
            out.resize(n);
            for (usize i = 0u; i < n; ++i) {
                const u32 bits = read_u32(b.data() + i * 4u, be);
                f32 fv = 0.0f;
                mem_copy(&fv, &bits, sizeof(f32));
                out[i] = as<f64>(fv);
            }
            return out;
        }
        case Vr::Fd:
        case Vr::Od: {
            const usize n = b.size() / 8u;
            out.resize(n);
            for (usize i = 0u; i < n; ++i) {
                const u64 bits = read_u64(b.data() + i * 8u, be);
                f64 dv = 0.0;
                mem_copy(&dv, &bits, sizeof(f64));
                out[i] = dv;
            }
            return out;
        }
        case Vr::Ds:
        case Vr::Is: {
            StringRef s = trim_dicom_string(b, elem.vr);
            while (!s.empty()) {
                const usize sep = s.find('\\');
                const StringRef part = (sep == kInvalidIndex) ? s.trim() : s.substr(0u, sep).trim();
                if (!part.empty()) {
                    const auto parsed = parse_f64(part);
                    if (parsed.is_ok()) {
                        out.push_back(parsed.value());
                    }
                }
                if (sep == kInvalidIndex) {
                    break;
                }
                s = s.substr(sep + 1u);
            }
            return out;
        }
        default:
            return out;
    }
}

const DataElement* Dataset::find(Tag tag) const noexcept {
    for (usize i = 0u; i < elements.size(); ++i) {
        if (elements[i].tag == tag) {
            return &elements[i];
        }
    }
    return nullptr;
}

DataElement* Dataset::find_mut(Tag tag) noexcept {
    for (usize i = 0u; i < elements.size(); ++i) {
        if (elements[i].tag == tag) {
            return &elements[i];
        }
    }
    return nullptr;
}

Optional<String> Dataset::get_string(Tag tag, Allocator* alloc) const {
    const DataElement* el = find(tag);
    if (!el) {
        return kNullOpt;
    }
    return element_to_string(*el, alloc);
}

Optional<u32> Dataset::get_u32(Tag tag) const noexcept {
    const DataElement* el = find(tag);
    if (!el) {
        return kNullOpt;
    }
    const ByteRef b = el->value.as_ref();
    if (el->vr == Vr::Us && b.size() >= 2u) {
        return as<u32>(read_u16(b.data(), el->big_endian));
    }
    if ((el->vr == Vr::Ul || el->vr == Vr::Sl) && b.size() >= 4u) {
        return read_u32(b.data(), el->big_endian);
    }
    if (vr_is_string(el->vr)) {
        const StringRef s = trim_dicom_string(b, el->vr);
        const usize sep = s.find('\\');
        const StringRef first = (sep == kInvalidIndex) ? s : s.substr(0u, sep).trim();
        const auto parsed = parse_u64(first);
        if (parsed.is_ok()) {
            return as<u32>(parsed.value());
        }
    }
    return kNullOpt;
}

Optional<i32> Dataset::get_i32(Tag tag) const noexcept {
    const DataElement* el = find(tag);
    if (!el) {
        return kNullOpt;
    }
    const ByteRef b = el->value.as_ref();
    if (el->vr == Vr::Ss && b.size() >= 2u) {
        return as<i32>(as<i16>(read_u16(b.data(), el->big_endian)));
    }
    if (el->vr == Vr::Us && b.size() >= 2u) {
        return as<i32>(read_u16(b.data(), el->big_endian));
    }
    if ((el->vr == Vr::Sl || el->vr == Vr::Ul) && b.size() >= 4u) {
        return as<i32>(read_u32(b.data(), el->big_endian));
    }
    if (vr_is_string(el->vr)) {
        const StringRef s = trim_dicom_string(b, el->vr);
        const usize sep = s.find('\\');
        const StringRef first = (sep == kInvalidIndex) ? s : s.substr(0u, sep).trim();
        const auto parsed = parse_i64(first);
        if (parsed.is_ok()) {
            return as<i32>(parsed.value());
        }
    }
    return kNullOpt;
}

Optional<f64> Dataset::get_f64(Tag tag) const noexcept {
    const DataElement* el = find(tag);
    if (!el) {
        return kNullOpt;
    }
    ArenaTemp scratch = get_scratch();
    const Array<f64> vals = element_to_f64_array(*el, scratch.allocator());
    if (vals.empty()) {
        return kNullOpt;
    }
    return vals[0];
}

Array<f64> Dataset::get_f64_array(Tag tag, Allocator* alloc) const {
    const DataElement* el = find(tag);
    if (!el) {
        return Array<f64>(alloc);
    }
    return element_to_f64_array(*el, alloc);
}

bool is_dicom_bytes(ByteRef bytes) noexcept {
    if (bytes.size() >= 132u && bytes[128] == as<u8>('D') && bytes[129] == as<u8>('I') &&
        bytes[130] == as<u8>('C') && bytes[131] == as<u8>('M')) {
        return true;
    }
    return looks_like_legacy_acr_nema(bytes, bytes.size());
}

bool is_dicom_file(StringRef path) noexcept {
    auto r = FileReader::open(path);
    if (r.is_err()) {
        return false;
    }
    const u64 file_sz = r.value().size();
    if (file_sz < 8u) {
        return false;
    }
    u8 hdr[256];
    auto rd = r.value().read_at(0u, MutByteRef(hdr, sizeof(hdr)));
    if (rd.is_err() || rd.value() < 8u) {
        return false;
    }
    const ByteRef head(hdr, rd.value());
    if (head.size() >= 132u && head[128] == as<u8>('D') && head[129] == as<u8>('I') &&
        head[130] == as<u8>('C') && head[131] == as<u8>('M')) {
        return true;
    }
    const usize capped_sz = (file_sz > as<u64>(Limits<usize>::kMax))
                                ? Limits<usize>::kMax
                                : as<usize>(file_sz);
    return looks_like_legacy_acr_nema(head, capped_sz);
}

Result<Document> parse_dicom(ByteRef bytes, const ReadOptions& opts, Allocator* alloc) {
    if (bytes.empty() || bytes.size() > opts.max_bytes) {
        return ErrorCode::InvalidData;
    }
    if (!is_dicom_bytes(bytes)) {
        return ErrorCode::InvalidData;
    }

    Allocator* out_alloc = alloc ? alloc : default_allocator();
    Document doc(out_alloc);
    doc.file_size = bytes.size();

    usize pos = 0u;
    if (bytes.size() >= 132u && bytes[128] == as<u8>('D') && bytes[129] == as<u8>('I') &&
        bytes[130] == as<u8>('C') && bytes[131] == as<u8>('M')) {
        doc.has_preamble = true;
        pos = 132u;
    } else {
        doc.has_preamble = false;
        const Vr first_vr = vr_from_chars(as<char>(bytes[4]), as<char>(bytes[5]));
        doc.transfer_syntax = (first_vr != Vr::Unknown)
                                  ? TransferSyntax::ExplicitVrLittleEndian
                                  : TransferSyntax::ImplicitVrLittleEndian;
    }

    // Parse Group 0002 File Meta Information (always Explicit VR Little Endian).
    if (doc.has_preamble && pos + 8u <= bytes.size() && read_u16_le(bytes.data() + pos) == 0x0002u) {
        ParseContext meta_ctx;
        meta_ctx.data = bytes.data();
        meta_ctx.size = bytes.size();
        meta_ctx.explicit_vr = true;
        meta_ctx.big_endian = false;
        meta_ctx.retain_pixel_data = false;
        meta_ctx.max_depth = opts.max_sequence_depth;
        meta_ctx.alloc = out_alloc;

        // If (0002,0000) FileMetaInformationGroupLength is present, use it as exact boundary;
        // otherwise scan while group == 0x0002.
        usize meta_limit = bytes.size();
        if (pos + 12u <= bytes.size() && read_u16_le(bytes.data() + pos) == 0x0002u &&
            read_u16_le(bytes.data() + pos + 2u) == 0x0000u &&
            bytes[pos + 4u] == as<u8>('U') && bytes[pos + 5u] == as<u8>('L') &&
            read_u16_le(bytes.data() + pos + 6u) == 4u) {
            const u32 group_len = read_u32_le(bytes.data() + pos + 8u);
            if (pos + 12u + as<usize>(group_len) <= bytes.size()) {
                meta_limit = pos + 12u + as<usize>(group_len);
            }
        } else {
            usize scan = pos;
            while (scan + 8u <= bytes.size() && read_u16_le(bytes.data() + scan) == 0x0002u) {
                const Vr vr = vr_from_chars(as<char>(bytes[scan + 4u]), as<char>(bytes[scan + 5u]));
                usize hdr = 8u;
                u32 vlen = 0u;
                if (vr != Vr::Unknown && vr_uses_explicit_32bit_length(vr)) {
                    if (scan + 12u > bytes.size()) break;
                    hdr = 12u;
                    vlen = read_u32_le(bytes.data() + scan + 8u);
                } else {
                    vlen = as<u32>(read_u16_le(bytes.data() + scan + 6u));
                }
                if (scan + hdr + as<usize>(vlen) > bytes.size()) break;
                scan += hdr + as<usize>(vlen);
            }
            meta_limit = scan;
        }

        KEEL_TRY(parse_dataset_range(meta_ctx, pos, meta_limit, false, 0u, doc.meta));
        pos = meta_limit;

        if (const auto ts_uid = doc.meta.get_string(Tag{0x0002u, 0x0010u})) {
            doc.transfer_syntax = transfer_syntax_from_uid(ts_uid->as_ref());
        }
    }

    ArenaTemp scratch = get_scratch(alloc);
    Array<u8> inflated_body(scratch.allocator());
    const u8* body_ptr = bytes.data() + pos;
    usize body_len = bytes.size() - pos;

    if (doc.transfer_syntax == TransferSyntax::DeflatedExplicitVrLittleEndian && body_len > 0u) {
        compress::InflateOptions inf_opts;
        inf_opts.max_output_bytes = opts.max_bytes;
        auto inf_res = compress::inflate_raw(ByteRef(body_ptr, body_len), inf_opts, scratch.allocator());
        if (inf_res.is_err()) {
            // Some producers wrap deflated datasets in RFC 1950 ZLIB rather than raw RFC 1951.
            inf_res = compress::zlib_decompress(ByteRef(body_ptr, body_len), inf_opts, scratch.allocator());
        }
        if (inf_res.is_err()) {
            return inf_res.error();
        }
        inflated_body = keel::move(inf_res.value());
        body_ptr = inflated_body.data();
        body_len = inflated_body.size();
    }

    ParseContext body_ctx;
    body_ctx.data = body_ptr;
    body_ctx.size = body_len;
    body_ctx.explicit_vr = (doc.transfer_syntax != TransferSyntax::ImplicitVrLittleEndian);
    body_ctx.big_endian = (doc.transfer_syntax == TransferSyntax::ExplicitVrBigEndian);
    body_ctx.retain_pixel_data = opts.retain_pixel_data;
    body_ctx.max_depth = opts.max_sequence_depth;
    body_ctx.alloc = out_alloc;

    usize body_pos = 0u;
    KEEL_TRY(parse_dataset_range(body_ctx, body_pos, body_len, false, 0u, doc.dataset));
    return doc;
}

Result<Document> read_dicom_info(StringRef path, Allocator* alloc) {
    ArenaTemp scratch = get_scratch(alloc);
    KEEL_TRY_ASSIGN(Array<u8> raw, fs_read_file(path, scratch.allocator()));
    ReadOptions opts;
    opts.retain_pixel_data = false;
    return parse_dicom(raw.as_ref(), opts, alloc);
}

Result<PixelBuffer> decode_dicom_pixels(const Document& doc, Allocator* alloc) {
    Allocator* out_alloc = alloc ? alloc : default_allocator();
    PixelBuffer out(out_alloc);

    const DataElement* pix_el = doc.dataset.find(Tag{0x7FE0u, 0x0010u});
    const u32 rows = doc.dataset.get_u32(Tag{0x0028u, 0x0010u}).value_or(0u);
    const u32 cols = doc.dataset.get_u32(Tag{0x0028u, 0x0011u}).value_or(0u);
    if (!pix_el || rows == 0u || cols == 0u) {
        // Valid metadata-only or nested-sequence DICOM with no root image payload: return empty PixelBuffer.
        return out;
    }

    const u16 spp = as<u16>(doc.dataset.get_u32(Tag{0x0028u, 0x0002u}).value_or(1u));
    const u16 planar = as<u16>(doc.dataset.get_u32(Tag{0x0028u, 0x0006u}).value_or(0u));
    const i32 frames_i = doc.dataset.get_i32(Tag{0x0028u, 0x0008u}).value_or(1);
    const u32 frames = (frames_i > 0) ? as<u32>(frames_i) : 1u;
    const u16 bits_alloc = as<u16>(doc.dataset.get_u32(Tag{0x0028u, 0x0100u}).value_or(16u));
    const u16 bits_stored = as<u16>(doc.dataset.get_u32(Tag{0x0028u, 0x0101u}).value_or(bits_alloc));
    const u16 high_bit = as<u16>(doc.dataset.get_u32(Tag{0x0028u, 0x0102u})
                                     .value_or(bits_stored > 0u ? as<u32>(bits_stored - 1u) : 0u));
    const u16 pixel_rep = as<u16>(doc.dataset.get_u32(Tag{0x0028u, 0x0103u}).value_or(0u));

    SampleFormat fmt = SampleFormat::U16;
    if (bits_alloc <= 8u) {
        fmt = (pixel_rep != 0u) ? SampleFormat::I8 : SampleFormat::U8;
    } else if (bits_alloc <= 16u) {
        fmt = (pixel_rep != 0u) ? SampleFormat::I16 : SampleFormat::U16;
    } else if (bits_alloc <= 32u) {
        fmt = (pixel_rep != 0u) ? SampleFormat::I32 : SampleFormat::U32;
    } else {
        return ErrorCode::NotSupported;
    }

    const usize bps = sample_format_byte_size(fmt);
    const auto p1 = checked_mul(as<usize>(rows), as<usize>(cols));
    const auto p2 = p1 ? checked_mul(*p1, as<usize>(spp)) : kNullOpt;
    const auto frame_bytes_opt = p2 ? checked_mul(*p2, bps) : kNullOpt;
    const auto total_bytes_opt = frame_bytes_opt ? checked_mul(*frame_bytes_opt, as<usize>(frames)) : kNullOpt;
    if (!total_bytes_opt) {
        return ErrorCode::OutOfRange;
    }
    const usize frame_pixels = *p1;
    const usize frame_bytes = *frame_bytes_opt;
    const usize total_bytes = *total_bytes_opt;

    out.rows = rows;
    out.cols = cols;
    out.samples_per_pixel = spp;
    out.frames = frames;
    out.bits_allocated = bits_alloc;
    out.bits_stored = bits_stored;
    out.sample_format = fmt;
    out.data.resize(total_bytes);

    if (!pix_el->fragments.empty()) {
        ArenaTemp scratch = get_scratch(alloc);
        if (doc.transfer_syntax == TransferSyntax::RleLossless) {
            if (pix_el->fragments.size() < as<usize>(frames)) {
                return ErrorCode::InvalidData;
            }
            for (u32 f = 0u; f < frames; ++f) {
                MutByteRef dst_frame(out.data.data() + as<usize>(f) * frame_bytes, frame_bytes);
                KEEL_TRY(decode_rle_frame(pix_el->fragments[f].as_ref(), rows, cols, spp,
                                          as<u16>(bps), dst_frame, scratch.allocator()));
            }
            apply_signed_bit_extension(MutByteRef(out.data.data(), out.data.size()), fmt,
                                       bits_alloc, bits_stored, high_bit);
            return out;
        }
        if (doc.transfer_syntax == TransferSyntax::JpegBaseline) {
            for (u32 f = 0u; f < frames; ++f) {
                if (as<usize>(f) >= pix_el->fragments.size()) {
                    return ErrorCode::InvalidData;
                }
                imagefile::ImageDecodeOptions jopts;
                jopts.max_width = max<u32>(cols, 65535u);
                jopts.max_height = max<u32>(rows, 65535u);
                KEEL_TRY_ASSIGN(imagefile::Image decoded,
                                imagefile::decode_jpeg(pix_el->fragments[f].as_ref(), jopts, scratch.allocator()));
                if (decoded.width != cols || decoded.height != rows || decoded.channels != spp ||
                    decoded.pixels.size() != frame_bytes) {
                    return ErrorCode::InvalidData;
                }
                mem_copy(out.data.data() + as<usize>(f) * frame_bytes, decoded.pixels.data(), frame_bytes);
            }
            return out;
        }
        return ErrorCode::NotSupported;
    }

    const ByteRef src = pix_el->value.as_ref();
    if (bits_alloc == 1u) {
        // 1-bit single-bit pixel packing (LSB-first per byte in DICOM).
        const usize total_samples = frame_pixels * as<usize>(spp) * as<usize>(frames);
        if (src.size() * 8u < total_samples) {
            return ErrorCode::InvalidData;
        }
        for (usize i = 0u; i < total_samples; ++i) {
            out.data[i] = as<u8>((src[i >> 3u] >> (i & 7u)) & 1u);
        }
        return out;
    }

    if (src.size() < total_bytes) {
        return ErrorCode::InvalidData;
    }

    const bool be = (doc.transfer_syntax == TransferSyntax::ExplicitVrBigEndian);
    if (planar == 1u && spp > 1u) {
        // Color-by-plane [ch][r][c] -> interleaved [r][c][ch] per frame.
        for (u32 f = 0u; f < frames; ++f) {
            const u8* fsrc = src.data() + as<usize>(f) * frame_bytes;
            u8* fdst = out.data.data() + as<usize>(f) * frame_bytes;
            for (u16 ch = 0u; ch < spp; ++ch) {
                const u8* psrc = fsrc + as<usize>(ch) * frame_pixels * bps;
                for (usize p = 0u; p < frame_pixels; ++p) {
                    u8* d = fdst + (p * as<usize>(spp) + as<usize>(ch)) * bps;
                    const u8* s = psrc + p * bps;
                    if (be && bps == 2u) {
                        d[0] = s[1];
                        d[1] = s[0];
                    } else if (be && bps == 4u) {
                        d[0] = s[3];
                        d[1] = s[2];
                        d[2] = s[1];
                        d[3] = s[0];
                    } else {
                        mem_copy(d, s, bps);
                    }
                }
            }
        }
    } else if (!be || bps == 1u) {
        mem_copy(out.data.data(), src.data(), total_bytes);
    } else if (bps == 2u) {
        const usize n = total_bytes / 2u;
        for (usize i = 0u; i < n; ++i) {
            out.data[i * 2u] = src[i * 2u + 1u];
            out.data[i * 2u + 1u] = src[i * 2u];
        }
    } else {
        const usize n = total_bytes / 4u;
        for (usize i = 0u; i < n; ++i) {
            out.data[i * 4u] = src[i * 4u + 3u];
            out.data[i * 4u + 1u] = src[i * 4u + 2u];
            out.data[i * 4u + 2u] = src[i * 4u + 1u];
            out.data[i * 4u + 3u] = src[i * 4u];
        }
    }

    if (pixel_rep != 0u) {
        apply_signed_bit_extension(MutByteRef(out.data.data(), out.data.size()), fmt,
                                   bits_alloc, bits_stored, high_bit);
    }
    return out;
}

Result<PixelBuffer> decode_dicom_pixels(ByteRef bytes, Allocator* alloc) {
    ArenaTemp scratch = get_scratch(alloc);
    ReadOptions opts;
    opts.retain_pixel_data = true;
    KEEL_TRY_ASSIGN(Document doc, parse_dicom(bytes, opts, scratch.allocator()));
    return decode_dicom_pixels(doc, alloc);
}

Result<PixelBuffer> read_dicom_pixels(StringRef path, Allocator* alloc) {
    ArenaTemp scratch = get_scratch(alloc);
    KEEL_TRY_ASSIGN(Array<u8> raw, fs_read_file(path, scratch.allocator()));
    return decode_dicom_pixels(raw.as_ref(), alloc);
}

Result<Array<u8>> encode_dicom(const PixelBuffer& pixels, const WriteOptions& opts, Allocator* alloc) {
    if (pixels.empty()) {
        return ErrorCode::InvalidArgument;
    }
    if (pixels.rows > 65535u || pixels.cols > 65535u ||
        (pixels.samples_per_pixel != 1u && pixels.samples_per_pixel != 3u)) {
        return ErrorCode::InvalidArgument;
    }

    const usize bps = sample_format_byte_size(pixels.sample_format);
    const auto p1 = checked_mul(as<usize>(pixels.rows), as<usize>(pixels.cols));
    const auto p2 = p1 ? checked_mul(*p1, as<usize>(pixels.samples_per_pixel)) : kNullOpt;
    const auto p3 = p2 ? checked_mul(*p2, bps) : kNullOpt;
    const auto needed = p3 ? checked_mul(*p3, as<usize>(pixels.frames)) : kNullOpt;
    if (!needed || pixels.data.size() < *needed) {
        return ErrorCode::InvalidArgument;
    }

    Allocator* out_alloc = alloc ? alloc : default_allocator();
    ArenaTemp scratch = get_scratch(alloc);
    Allocator* sa = scratch.allocator();

    const String gen_sop = opts.sop_instance_uid.empty() ? generate_uid(sa) : String(sa);
    const String gen_study = opts.study_instance_uid.empty() ? generate_uid(sa) : String(sa);
    const String gen_series = opts.series_instance_uid.empty() ? generate_uid(sa) : String(sa);

    const StringRef sop_class = opts.sop_class_uid.empty()
                                    ? StringRef("1.2.840.10008.5.1.4.1.1.7")
                                    : opts.sop_class_uid;
    const StringRef sop_inst = opts.sop_instance_uid.empty() ? gen_sop.as_ref() : opts.sop_instance_uid;
    const StringRef study_uid = opts.study_instance_uid.empty() ? gen_study.as_ref() : opts.study_instance_uid;
    const StringRef series_uid = opts.series_instance_uid.empty() ? gen_series.as_ref() : opts.series_instance_uid;
    const StringRef modality = opts.modality.empty() ? StringRef("OT") : opts.modality;
    const StringRef photo = !opts.photometric_interpretation.empty()
                                ? opts.photometric_interpretation
                                : ((pixels.samples_per_pixel == 3u) ? StringRef("RGB") : StringRef("MONOCHROME2"));

    const u16 bits_alloc = as<u16>(bps * 8u);
    const u16 bits_stored = (opts.bits_stored > 0u && opts.bits_stored <= bits_alloc)
                                ? opts.bits_stored
                                : ((pixels.bits_stored > 0u && pixels.bits_stored <= bits_alloc)
                                       ? pixels.bits_stored
                                       : bits_alloc);
    const u16 pixel_rep = (pixels.sample_format == SampleFormat::I8 ||
                           pixels.sample_format == SampleFormat::I16 ||
                           pixels.sample_format == SampleFormat::I32)
                              ? u16{1u}
                              : u16{0u};

    // Build Group 0002 File Meta body (elements after 0002,0000).
    Array<u8> meta_body(sa);
    meta_body.reserve(256u);
    const u8 ver_bytes[2] = {0u, 1u};
    append_explicit_element(meta_body, Tag{0x0002u, 0x0001u}, Vr::Ob, ByteRef(ver_bytes, 2u));
    append_string_element(meta_body, Tag{0x0002u, 0x0002u}, Vr::Ui, sop_class);
    append_string_element(meta_body, Tag{0x0002u, 0x0003u}, Vr::Ui, sop_inst);
    append_string_element(meta_body, Tag{0x0002u, 0x0010u}, Vr::Ui, "1.2.840.10008.1.2.1");
    append_string_element(meta_body, Tag{0x0002u, 0x0012u}, Vr::Ui, "2.25.1");
    append_string_element(meta_body, Tag{0x0002u, 0x0013u}, Vr::Sh, "KEEL_DICOM_1_0");

    // Assemble sorted main dataset elements before appending to output.
    Dataset ds(sa);
    auto put_elem = [&](DataElement&& e) {
        if (DataElement* existing = ds.find_mut(e.tag)) {
            *existing = keel::move(e);
        } else {
            ds.elements.push_back(keel::move(e));
        }
    };
    auto add_str = [&](Tag t, Vr vr, StringRef v) {
        DataElement e(sa);
        e.tag = t;
        e.vr = vr;
        e.value.append(ByteRef(reinterpret_cast<const u8*>(v.data()), v.size()));
        put_elem(keel::move(e));
    };
    auto add_u16 = [&](Tag t, u16 v) {
        DataElement e(sa);
        e.tag = t;
        e.vr = Vr::Us;
        write_u16_le(e.value, v);
        put_elem(keel::move(e));
    };

    add_str(Tag{0x0008u, 0x0016u}, Vr::Ui, sop_class);
    add_str(Tag{0x0008u, 0x0018u}, Vr::Ui, sop_inst);
    add_str(Tag{0x0008u, 0x0060u}, Vr::Cs, modality);
    if (!opts.study_description.empty()) {
        add_str(Tag{0x0008u, 0x1030u}, Vr::Lo, opts.study_description);
    }
    if (!opts.series_description.empty()) {
        add_str(Tag{0x0008u, 0x103Eu}, Vr::Lo, opts.series_description);
    }
    if (!opts.patient_name.empty()) {
        add_str(Tag{0x0010u, 0x0010u}, Vr::Pn, opts.patient_name);
    }
    if (!opts.patient_id.empty()) {
        add_str(Tag{0x0010u, 0x0020u}, Vr::Lo, opts.patient_id);
    }
    add_str(Tag{0x0020u, 0x000Du}, Vr::Ui, study_uid);
    add_str(Tag{0x0020u, 0x000Eu}, Vr::Ui, series_uid);

    add_u16(Tag{0x0028u, 0x0002u}, pixels.samples_per_pixel);
    add_str(Tag{0x0028u, 0x0004u}, Vr::Cs, photo);
    if (pixels.samples_per_pixel > 1u) {
        add_u16(Tag{0x0028u, 0x0006u}, 0u);
    }
    if (pixels.frames > 1u) {
        char fbuf[32];
        add_str(Tag{0x0028u, 0x0008u}, Vr::Is,
                format_u64_to(as<u64>(pixels.frames), MutStringRef(fbuf, sizeof(fbuf))));
    }
    add_u16(Tag{0x0028u, 0x0010u}, as<u16>(pixels.rows));
    add_u16(Tag{0x0028u, 0x0011u}, as<u16>(pixels.cols));
    if (opts.pixel_spacing_row > 0.0 && opts.pixel_spacing_col > 0.0) {
        Array<u8> tmp(sa);
        append_ds_pair(tmp, Tag{0x0028u, 0x0030u}, opts.pixel_spacing_row, opts.pixel_spacing_col);
        // Extract raw value from encoded element (header is 8 bytes).
        if (tmp.size() > 8u) {
            const u16 len = read_u16_le(tmp.data() + 6u);
            add_str(Tag{0x0028u, 0x0030u}, Vr::Ds,
                    StringRef(reinterpret_cast<const char*>(tmp.data() + 8u), as<usize>(len)));
        }
    }
    add_u16(Tag{0x0028u, 0x0100u}, bits_alloc);
    add_u16(Tag{0x0028u, 0x0101u}, bits_stored);
    add_u16(Tag{0x0028u, 0x0102u}, as<u16>(bits_stored - 1u));
    add_u16(Tag{0x0028u, 0x0103u}, pixel_rep);

    if (opts.has_window) {
        char b1[64];
        char b2[64];
        add_str(Tag{0x0028u, 0x1050u}, Vr::Ds, format_f64_general_to(opts.window_center, 12, MutStringRef(b1, sizeof(b1))));
        add_str(Tag{0x0028u, 0x1051u}, Vr::Ds, format_f64_general_to(opts.window_width, 12, MutStringRef(b2, sizeof(b2))));
    }
    if (opts.has_rescale) {
        char b1[64];
        char b2[64];
        add_str(Tag{0x0028u, 0x1052u}, Vr::Ds, format_f64_general_to(opts.rescale_intercept, 12, MutStringRef(b1, sizeof(b1))));
        add_str(Tag{0x0028u, 0x1053u}, Vr::Ds, format_f64_general_to(opts.rescale_slope, 12, MutStringRef(b2, sizeof(b2))));
    }

    for (usize i = 0u; i < opts.extra_elements.size(); ++i) {
        const DataElement& ex = opts.extra_elements[i];
        if (ex.tag.group <= 0x0002u || ex.tag == Tag{0x7FE0u, 0x0010u} || ex.vr == Vr::Sq) {
            continue;
        }
        DataElement copy(sa);
        copy.tag = ex.tag;
        copy.vr = (ex.vr == Vr::Unknown) ? Vr::Ob : ex.vr;
        copy.value = ex.value.clone(sa);
        put_elem(keel::move(copy));
    }

    // Sort dataset elements strictly ascending by (group, element) per PS3.5.
    sort(ds.elements.begin(), ds.elements.end(),
         [](const DataElement& a, const DataElement& b) noexcept { return a.tag < b.tag; });

    Array<u8> out(out_alloc);
    out.reserve(132u + 16u + meta_body.size() + ds.elements.size() * 24u + *needed + 16u);
    out.resize(128u);
    fill(out.data(), out.data() + 128u, u8{0u});
    const u8 magic[4] = {as<u8>('D'), as<u8>('I'), as<u8>('C'), as<u8>('M')};
    out.append(ByteRef(magic, 4u));

    append_u32_element(out, Tag{0x0002u, 0x0000u}, as<u32>(meta_body.size()));
    out.append(meta_body.as_ref());

    for (usize i = 0u; i < ds.elements.size(); ++i) {
        append_explicit_element(out, ds.elements[i].tag, ds.elements[i].vr, ds.elements[i].value.as_ref());
    }

    const Vr pix_vr = (bps >= 2u) ? Vr::Ow : Vr::Ob;
    append_explicit_element(out, Tag{0x7FE0u, 0x0010u}, pix_vr, ByteRef(pixels.data.data(), *needed));
    return out;
}

Error write_dicom(StringRef path, const PixelBuffer& pixels, const WriteOptions& opts, Allocator* alloc) {
    ArenaTemp scratch = get_scratch(alloc);
    KEEL_TRY_ASSIGN(Array<u8> encoded, encode_dicom(pixels, opts, scratch.allocator()));
    return fs_write_file(path, encoded.as_ref());
}

String generate_uid(Allocator* alloc) {
    u8 rnd[16] = {};
    if (os_random_bytes(MutArrayRef<u8>(rnd, 16u)).is_err()) {
        // Deterministic fallback should OS CSPRNG ever be unavailable.
        rnd[0] = 1u;
    }
    // Enforce RFC 4122 v4 variant bits so the 128-bit integer is always non-zero and standard-formed.
    rnd[6] = as<u8>((rnd[6] & 0x0Fu) | 0x40u);
    rnd[8] = as<u8>((rnd[8] & 0x3Fu) | 0x80u);

    u32 limbs[4] = {
        read_u32_be(rnd),
        read_u32_be(rnd + 4u),
        read_u32_be(rnd + 8u),
        read_u32_be(rnd + 12u),
    };

    char rev_digits[48];
    usize ndigits = 0u;
    while (limbs[0] != 0u || limbs[1] != 0u || limbs[2] != 0u || limbs[3] != 0u) {
        u64 rem = 0u;
        for (usize i = 0u; i < 4u; ++i) {
            const u64 cur = (rem << 32u) | as<u64>(limbs[i]);
            limbs[i] = as<u32>(cur / 10u);
            rem = cur % 10u;
        }
        rev_digits[ndigits++] = as<char>('0' + as<i32>(rem));
    }
    if (ndigits == 0u) {
        rev_digits[ndigits++] = '0';
    }

    String uid(alloc);
    uid.reserve(5u + ndigits);
    uid.append("2.25.");
    for (usize i = ndigits; i > 0u; --i) {
        uid.push_back(rev_digits[i - 1u]);
    }
    return uid;
}

} // namespace keel::dicom
