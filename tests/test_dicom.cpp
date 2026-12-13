#include "keel/dicom.h"

#include "keel/algo.h"
#include "keel/compress/deflate.h"
#include "keel/format.h"
#include "keel/fs.h"
#include "keel/imagefile.h"
#include "keel/io.h"
#include "keel/math.h"
#include "keel/memory.h"

using namespace keel;
using namespace keel::dicom;

namespace {

i32 g_passed = 0;
i32 g_failed = 0;

#define TEST_CHECK(cond)                                                                           \
    do {                                                                                           \
        if (!(cond)) {                                                                             \
            keel::eprintln("FAIL: {} ({}:{})", #cond, __FILE__, __LINE__);                         \
            ++g_failed;                                                                            \
        } else {                                                                                   \
            ++g_passed;                                                                            \
        }                                                                                          \
    } while (0)

void push_u16_le(Array<u8>& b, u16 v) {
    b.push_back(as<u8>(v & 0xFFu));
    b.push_back(as<u8>((v >> 8u) & 0xFFu));
}

void push_u32_le(Array<u8>& b, u32 v) {
    b.push_back(as<u8>(v & 0xFFu));
    b.push_back(as<u8>((v >> 8u) & 0xFFu));
    b.push_back(as<u8>((v >> 16u) & 0xFFu));
    b.push_back(as<u8>((v >> 24u) & 0xFFu));
}

void push_u16_be(Array<u8>& b, u16 v) {
    b.push_back(as<u8>((v >> 8u) & 0xFFu));
    b.push_back(as<u8>(v & 0xFFu));
}

void push_u32_be(Array<u8>& b, u32 v) {
    b.push_back(as<u8>((v >> 24u) & 0xFFu));
    b.push_back(as<u8>((v >> 16u) & 0xFFu));
    b.push_back(as<u8>((v >> 8u) & 0xFFu));
    b.push_back(as<u8>(v & 0xFFu));
}

void test_uid_and_dictionary() {
    const String u1 = generate_uid();
    const String u2 = generate_uid();
    TEST_CHECK(u1.as_ref().starts_with("2.25."));
    TEST_CHECK(u2.as_ref().starts_with("2.25."));
    TEST_CHECK(u1 != u2);
    TEST_CHECK(u1.size() <= 64u);
    for (char ch : u1) {
        TEST_CHECK((ch >= '0' && ch <= '9') || ch == '.');
    }

    const TagDictEntry* rows_e = lookup_tag(Tag{0x0028u, 0x0010u});
    TEST_CHECK(rows_e != nullptr);
    if (rows_e) {
        TEST_CHECK(rows_e->keyword == "Rows");
        TEST_CHECK(rows_e->default_vr == Vr::Us);
    }
    const TagDictEntry* kw_e = lookup_keyword("PhotometricInterpretation");
    TEST_CHECK(kw_e != nullptr);
    if (kw_e) {
        TEST_CHECK(kw_e->tag == (Tag{0x0028u, 0x0004u}));
    }
}

void test_encode_decode_u16_and_sequences() {
    PixelBuffer pb;
    pb.rows = 4u;
    pb.cols = 6u;
    pb.samples_per_pixel = 1u;
    pb.frames = 1u;
    pb.bits_allocated = 16u;
    pb.bits_stored = 12u;
    pb.sample_format = SampleFormat::U16;
    pb.data.resize(4u * 6u * 2u);
    for (u32 i = 0u; i < 24u; ++i) {
        const u16 val = as<u16>(i * 137u);
        pb.data[i * 2u] = as<u8>(val & 0xFFu);
        pb.data[i * 2u + 1u] = as<u8>((val >> 8u) & 0xFFu);
    }

    DataElement priv;
    priv.tag = Tag{0x7001u, 0x0002u};
    priv.vr = Vr::Ob;
    priv.value.resize(10u);
    for (usize i = 0u; i < 10u; ++i) {
        priv.value[i] = as<u8>(0xA0u + i);
    }

    WriteOptions wopts;
    wopts.modality = "DX";
    wopts.photometric_interpretation = "MONOCHROME1";
    wopts.bits_stored = 12u;
    wopts.pixel_spacing_row = 0.075;
    wopts.pixel_spacing_col = 0.119;
    wopts.has_window = true;
    wopts.window_center = 2048.0;
    wopts.window_width = 4096.0;
    wopts.has_rescale = true;
    wopts.rescale_slope = 2.0;
    wopts.rescale_intercept = -1024.0;
    wopts.extra_elements = ArrayRef<DataElement>(&priv, 1u);

    auto enc_res = encode_dicom(pb, wopts);
    TEST_CHECK(enc_res.is_ok());
    if (enc_res.is_err()) return;
    const Array<u8>& bytes = enc_res.value();
    TEST_CHECK(is_dicom_bytes(bytes.as_ref()));

    auto doc_res = parse_dicom(bytes.as_ref());
    TEST_CHECK(doc_res.is_ok());
    if (doc_res.is_err()) return;
    const Document& doc = doc_res.value();

    TEST_CHECK(doc.dataset.get_u32(Tag{0x0028u, 0x0010u}).value_or(0u) == 4u);
    TEST_CHECK(doc.dataset.get_u32(Tag{0x0028u, 0x0011u}).value_or(0u) == 6u);
    TEST_CHECK(doc.dataset.get_u32(Tag{0x0028u, 0x0101u}).value_or(0u) == 12u);
    TEST_CHECK(doc.dataset.get_string(Tag{0x0008u, 0x0060u}).value_or(String{}).as_ref() == "DX");
    TEST_CHECK(doc.dataset.get_string(Tag{0x0028u, 0x0004u}).value_or(String{}).as_ref() == "MONOCHROME1");

    const Array<f64> ps = doc.dataset.get_f64_array(Tag{0x0028u, 0x0030u});
    TEST_CHECK(ps.size() == 2u);
    if (ps.size() == 2u) {
        TEST_CHECK(abs(ps[0] - 0.075) < 1e-9);
        TEST_CHECK(abs(ps[1] - 0.119) < 1e-9);
    }

    const DataElement* pfound = doc.dataset.find(Tag{0x7001u, 0x0002u});
    TEST_CHECK(pfound != nullptr && pfound->value.size() == 10u && pfound->value[3] == 0xA3u);

    auto dec_res = decode_dicom_pixels(doc);
    TEST_CHECK(dec_res.is_ok());
    if (dec_res.is_ok()) {
        const PixelBuffer& out = dec_res.value();
        TEST_CHECK(out.rows == 4u && out.cols == 6u && out.sample_format == SampleFormat::U16);
        TEST_CHECK(out.data.size() == pb.data.size());
        for (usize i = 0u; i < pb.data.size(); ++i) {
            TEST_CHECK(out.data[i] == pb.data[i]);
        }
    }
}

void test_icon_sequence_and_signed_12bit() {
    // Verify that an explicit-length IconImageSequence (0088,0200) containing a 2x2 thumbnail
    // does NOT clobber root Rows/Columns/PixelData, and signed 12-bit pixels sign-extend cleanly.
    Array<u8> raw;
    raw.resize(128u);
    fill(raw.data(), raw.data() + 128u, u8{0u});
    raw.append(ByteRef(reinterpret_cast<const u8*>("DICM"), 4u));

    // Minimal Group 0002 TransferSyntaxUID (Explicit VR LE)
    Array<u8> meta;
    push_u16_le(meta, 0x0002u);
    push_u16_le(meta, 0x0010u);
    meta.push_back(as<u8>('U'));
    meta.push_back(as<u8>('I'));
    const char ts[] = "1.2.840.10008.1.2.1";
    push_u16_le(meta, 20u);
    meta.append(ByteRef(reinterpret_cast<const u8*>(ts), 20u));

    push_u16_le(raw, 0x0002u);
    push_u16_le(raw, 0x0000u);
    raw.push_back(as<u8>('U'));
    raw.push_back(as<u8>('L'));
    push_u16_le(raw, 4u);
    push_u32_le(raw, as<u32>(meta.size()));
    raw.append(meta.as_ref());

    auto add_us = [&](Array<u8>& dst, u16 g, u16 e, u16 v) {
        push_u16_le(dst, g);
        push_u16_le(dst, e);
        dst.push_back(as<u8>('U'));
        dst.push_back(as<u8>('S'));
        push_u16_le(dst, 2u);
        push_u16_le(dst, v);
    };

    // Root image: 1x2 signed 12-bit (-5 and +7 stored in 12 bits)
    add_us(raw, 0x0028u, 0x0010u, 1u);
    add_us(raw, 0x0028u, 0x0011u, 2u);
    add_us(raw, 0x0028u, 0x0100u, 16u);
    add_us(raw, 0x0028u, 0x0101u, 12u);
    add_us(raw, 0x0028u, 0x0102u, 11u);
    add_us(raw, 0x0028u, 0x0103u, 1u);

    // IconImageSequence (0088,0200) with explicit length containing 8x8 Rows/Cols
    Array<u8> item_body;
    add_us(item_body, 0x0028u, 0x0010u, 8u);
    add_us(item_body, 0x0028u, 0x0011u, 8u);
    Array<u8> sq_body;
    push_u16_le(sq_body, 0xFFFEu);
    push_u16_le(sq_body, 0xE000u);
    push_u32_le(sq_body, as<u32>(item_body.size()));
    sq_body.append(item_body.as_ref());

    push_u16_le(raw, 0x0088u);
    push_u16_le(raw, 0x0200u);
    raw.push_back(as<u8>('S'));
    raw.push_back(as<u8>('Q'));
    push_u16_le(raw, 0u);
    push_u32_le(raw, as<u32>(sq_body.size()));
    raw.append(sq_body.as_ref());

    // Root PixelData (7FE0,0010): 12-bit two's complement -5 (0x0FFB) and +7 (0x0007)
    push_u16_le(raw, 0x7FE0u);
    push_u16_le(raw, 0x0010u);
    raw.push_back(as<u8>('O'));
    raw.push_back(as<u8>('W'));
    push_u16_le(raw, 0u);
    push_u32_le(raw, 4u);
    push_u16_le(raw, 0x0FFBu);
    push_u16_le(raw, 0x0007u);

    // Non-conformant trailing padding (FFFC,FFFC) with NUL VR bytes
    push_u16_le(raw, 0xFFFCu);
    push_u16_le(raw, 0xFFFCu);
    push_u16_le(raw, 0u);
    push_u16_le(raw, 0u);

    auto doc_res = parse_dicom(raw.as_ref());
    TEST_CHECK(doc_res.is_ok());
    if (doc_res.is_err()) return;
    const Document& doc = doc_res.value();
    TEST_CHECK(doc.dataset.get_u32(Tag{0x0028u, 0x0010u}).value_or(0u) == 1u);
    TEST_CHECK(doc.dataset.get_u32(Tag{0x0028u, 0x0011u}).value_or(0u) == 2u);
    const DataElement* icon_sq = doc.dataset.find(Tag{0x0088u, 0x0200u});
    TEST_CHECK(icon_sq != nullptr && icon_sq->items().size() == 1u);
    if (icon_sq && icon_sq->items().size() == 1u) {
        TEST_CHECK(icon_sq->items()[0].get_u32(Tag{0x0028u, 0x0010u}).value_or(0u) == 8u);
    }

    auto pix_res = decode_dicom_pixels(doc);
    TEST_CHECK(pix_res.is_ok());
    if (pix_res.is_ok()) {
        const PixelBuffer& pb = pix_res.value();
        TEST_CHECK(pb.sample_format == SampleFormat::I16);
        i16 s0 = 0;
        i16 s1 = 0;
        mem_copy(&s0, pb.data.data(), 2u);
        mem_copy(&s1, pb.data.data() + 2u, 2u);
        TEST_CHECK(s0 == -5);
        TEST_CHECK(s1 == 7);
    }
}

void test_implicit_big_endian_deflated_and_rle() {
    // 1) Legacy ACR-NEMA Implicit VR LE without 128-byte preamble
    Array<u8> acr;
    push_u16_le(acr, 0x0008u);
    push_u16_le(acr, 0x0060u);
    push_u32_le(acr, 2u);
    acr.push_back(as<u8>('C'));
    acr.push_back(as<u8>('T'));
    push_u16_le(acr, 0x0028u);
    push_u16_le(acr, 0x0010u);
    push_u32_le(acr, 2u);
    push_u16_le(acr, 2u);
    push_u16_le(acr, 0x0028u);
    push_u16_le(acr, 0x0011u);
    push_u32_le(acr, 2u);
    push_u16_le(acr, 2u);
    push_u16_le(acr, 0x0028u);
    push_u16_le(acr, 0x0100u);
    push_u32_le(acr, 2u);
    push_u16_le(acr, 8u);
    push_u16_le(acr, 0x7FE0u);
    push_u16_le(acr, 0x0010u);
    push_u32_le(acr, 4u);
    const u8 px4[4] = {10u, 20u, 30u, 40u};
    acr.append(ByteRef(px4, 4u));

    TEST_CHECK(is_dicom_bytes(acr.as_ref()));
    auto acr_pix = decode_dicom_pixels(acr.as_ref());
    TEST_CHECK(acr_pix.is_ok() && acr_pix.value().data.size() == 4u && acr_pix.value().data[2] == 30u);

    // 2) Explicit VR Big Endian (1.2.840.10008.1.2.2)
    Array<u8> be;
    be.resize(128u);
    fill(be.data(), be.data() + 128u, u8{0u});
    be.append(ByteRef(reinterpret_cast<const u8*>("DICM"), 4u));
    const char ts_be[] = "1.2.840.10008.1.2.2\0";
    push_u16_le(be, 0x0002u);
    push_u16_le(be, 0x0010u);
    be.push_back(as<u8>('U'));
    be.push_back(as<u8>('I'));
    push_u16_le(be, 20u);
    be.append(ByteRef(reinterpret_cast<const u8*>(ts_be), 20u));

    auto add_us_be = [&](u16 g, u16 e, u16 v) {
        push_u16_be(be, g);
        push_u16_be(be, e);
        be.push_back(as<u8>('U'));
        be.push_back(as<u8>('S'));
        push_u16_be(be, 2u);
        push_u16_be(be, v);
    };
    add_us_be(0x0028u, 0x0010u, 1u);
    add_us_be(0x0028u, 0x0011u, 2u);
    add_us_be(0x0028u, 0x0100u, 16u);
    push_u16_be(be, 0x7FE0u);
    push_u16_be(be, 0x0010u);
    be.push_back(as<u8>('O'));
    be.push_back(as<u8>('W'));
    push_u16_be(be, 0u);
    push_u32_be(be, 4u);
    push_u16_be(be, 0x1234u);
    push_u16_be(be, 0xABCDu);

    auto be_pix = decode_dicom_pixels(be.as_ref());
    TEST_CHECK(be_pix.is_ok());
    if (be_pix.is_ok()) {
        u16 w0 = 0u;
        u16 w1 = 0u;
        mem_copy(&w0, be_pix.value().data.data(), 2u);
        mem_copy(&w1, be_pix.value().data.data() + 2u, 2u);
        TEST_CHECK(w0 == 0x1234u && w1 == 0xABCDu);
    }

    // 3) Deflated Explicit VR Little Endian (1.2.840.10008.1.2.1.99)
    Array<u8> def_body;
    push_u16_le(def_body, 0x0028u);
    push_u16_le(def_body, 0x0010u);
    def_body.push_back(as<u8>('U'));
    def_body.push_back(as<u8>('S'));
    push_u16_le(def_body, 2u);
    push_u16_le(def_body, 2u);
    push_u16_le(def_body, 0x0028u);
    push_u16_le(def_body, 0x0011u);
    def_body.push_back(as<u8>('U'));
    def_body.push_back(as<u8>('S'));
    push_u16_le(def_body, 2u);
    push_u16_le(def_body, 2u);
    push_u16_le(def_body, 0x0028u);
    push_u16_le(def_body, 0x0100u);
    def_body.push_back(as<u8>('U'));
    def_body.push_back(as<u8>('S'));
    push_u16_le(def_body, 2u);
    push_u16_le(def_body, 8u);
    push_u16_le(def_body, 0x7FE0u);
    push_u16_le(def_body, 0x0010u);
    def_body.push_back(as<u8>('O'));
    def_body.push_back(as<u8>('B'));
    push_u16_le(def_body, 0u);
    push_u32_le(def_body, 4u);
    def_body.append(ByteRef(px4, 4u));

    Array<u8> compressed = compress::deflate_raw(def_body.as_ref(), 6);
    Array<u8> def_dcm;
    def_dcm.resize(128u);
    fill(def_dcm.data(), def_dcm.data() + 128u, u8{0u});
    def_dcm.append(ByteRef(reinterpret_cast<const u8*>("DICM"), 4u));
    const char ts_def[] = "1.2.840.10008.1.2.1.99";
    push_u16_le(def_dcm, 0x0002u);
    push_u16_le(def_dcm, 0x0010u);
    def_dcm.push_back(as<u8>('U'));
    def_dcm.push_back(as<u8>('I'));
    push_u16_le(def_dcm, 22u);
    def_dcm.append(ByteRef(reinterpret_cast<const u8*>(ts_def), 22u));
    def_dcm.append(compressed.as_ref());

    auto def_pix = decode_dicom_pixels(def_dcm.as_ref());
    TEST_CHECK(def_pix.is_ok() && def_pix.value().data.size() == 4u && def_pix.value().data[3] == 40u);

    // 4) RLE Lossless (1.2.840.10008.1.2.5) 16-bit 1x3 image [0x1122, 0x1122, 0x1122]
    Array<u8> rle_frag;
    rle_frag.resize(64u);
    fill(rle_frag.data(), rle_frag.data() + 64u, u8{0u});
    // num_segments = 2, seg0 (MSB) at offset 64, seg1 (LSB) at offset 66
    rle_frag[0] = 2u;
    rle_frag[4] = 64u;
    rle_frag[8] = 66u;
    // PackBits replicate run of 3 bytes (-2 = 0xFE): 0x11 for MSB, 0x22 for LSB
    rle_frag.push_back(0xFEu);
    rle_frag.push_back(0x11u);
    rle_frag.push_back(0xFEu);
    rle_frag.push_back(0x22u);

    Array<u8> rle_dcm;
    rle_dcm.resize(128u);
    fill(rle_dcm.data(), rle_dcm.data() + 128u, u8{0u});
    rle_dcm.append(ByteRef(reinterpret_cast<const u8*>("DICM"), 4u));
    const char ts_rle[] = "1.2.840.10008.1.2.5\0";
    push_u16_le(rle_dcm, 0x0002u);
    push_u16_le(rle_dcm, 0x0010u);
    rle_dcm.push_back(as<u8>('U'));
    rle_dcm.push_back(as<u8>('I'));
    push_u16_le(rle_dcm, 20u);
    rle_dcm.append(ByteRef(reinterpret_cast<const u8*>(ts_rle), 20u));
    auto add_us_rle = [&](u16 g, u16 e, u16 v) {
        push_u16_le(rle_dcm, g);
        push_u16_le(rle_dcm, e);
        rle_dcm.push_back(as<u8>('U'));
        rle_dcm.push_back(as<u8>('S'));
        push_u16_le(rle_dcm, 2u);
        push_u16_le(rle_dcm, v);
    };
    add_us_rle(0x0028u, 0x0010u, 1u);
    add_us_rle(0x0028u, 0x0011u, 3u);
    add_us_rle(0x0028u, 0x0100u, 16u);
    push_u16_le(rle_dcm, 0x7FE0u);
    push_u16_le(rle_dcm, 0x0010u);
    rle_dcm.push_back(as<u8>('O'));
    rle_dcm.push_back(as<u8>('B'));
    push_u16_le(rle_dcm, 0u);
    push_u32_le(rle_dcm, 0xFFFFFFFFu);
    // Empty Basic Offset Table item
    push_u16_le(rle_dcm, 0xFFFEu);
    push_u16_le(rle_dcm, 0xE000u);
    push_u32_le(rle_dcm, 0u);
    // RLE frame item
    push_u16_le(rle_dcm, 0xFFFEu);
    push_u16_le(rle_dcm, 0xE000u);
    push_u32_le(rle_dcm, as<u32>(rle_frag.size()));
    rle_dcm.append(rle_frag.as_ref());
    // Sequence delimitation item
    push_u16_le(rle_dcm, 0xFFFEu);
    push_u16_le(rle_dcm, 0xE0DDu);
    push_u32_le(rle_dcm, 0u);

    auto rle_pix = decode_dicom_pixels(rle_dcm.as_ref());
    TEST_CHECK(rle_pix.is_ok());
    if (rle_pix.is_ok()) {
        for (usize i = 0u; i < 3u; ++i) {
            u16 w = 0u;
            mem_copy(&w, rle_pix.value().data.data() + i * 2u, 2u);
            TEST_CHECK(w == 0x1122u);
        }
    }
}

void test_file_roundtrip() {
    auto tmp_res = fs_create_temp_file("keel_dicom_");
    TEST_CHECK(tmp_res.is_ok());
    if (tmp_res.is_err()) return;
    TempFile tf = keel::move(tmp_res.value());
    keel::discard(tf.file.close());

    PixelBuffer pb;
    pb.rows = 3u;
    pb.cols = 5u;
    pb.samples_per_pixel = 3u;
    pb.frames = 2u;
    pb.bits_allocated = 8u;
    pb.bits_stored = 8u;
    pb.sample_format = SampleFormat::U8;
    pb.data.resize(3u * 5u * 3u * 2u);
    for (usize i = 0u; i < pb.data.size(); ++i) {
        pb.data[i] = as<u8>((i * 29u) & 0xFFu);
    }

    TEST_CHECK(!is_dicom_file(tf.path.as_ref()));
    TEST_CHECK(write_dicom(tf.path.as_ref(), pb).is_ok());
    TEST_CHECK(is_dicom_file(tf.path.as_ref()));

    auto info_res = read_dicom_info(tf.path.as_ref());
    TEST_CHECK(info_res.is_ok());
    if (info_res.is_ok()) {
        TEST_CHECK(info_res.value().dataset.get_u32(Tag{0x0028u, 0x0010u}).value_or(0u) == 3u);
        TEST_CHECK(info_res.value().dataset.get_u32(Tag{0x0028u, 0x0011u}).value_or(0u) == 5u);
        TEST_CHECK(info_res.value().dataset.get_i32(Tag{0x0028u, 0x0008u}).value_or(0) == 2);
    }

    auto read_res = read_dicom_pixels(tf.path.as_ref());
    TEST_CHECK(read_res.is_ok());
    if (read_res.is_ok()) {
        TEST_CHECK(read_res.value().frames == 2u);
        TEST_CHECK(read_res.value().samples_per_pixel == 3u);
        TEST_CHECK(read_res.value().data.size() == pb.data.size());
        for (usize i = 0u; i < pb.data.size(); ++i) {
            TEST_CHECK(read_res.value().data[i] == pb.data[i]);
        }
    }

    keel::discard(fs_remove(tf.path.as_ref()));
}

} // namespace

int main() {
    test_uid_and_dictionary();
    test_encode_decode_u16_and_sequences();
    test_icon_sequence_and_signed_12bit();
    test_implicit_big_endian_deflated_and_rle();
    test_file_roundtrip();

    if (g_failed != 0) {
        keel::eprintln("{} keel::dicom test check(s) FAILED ({} passed)", g_failed, g_passed);
        return 1;
    }
    keel::println("All {} keel::dicom test checks passed.", g_passed);
    return 0;
}
