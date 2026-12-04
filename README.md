# keelcpp/dicom

Zero-STL C++20 DICOM / DICONDE (ISO 12052 / NEMA PS3.5 & PS3.10) container parser, pixel decoder, encoder, tag dictionary, and UID generator built on [`keelcpp/keel`](https://github.com/keelcpp/keel), [`keelcpp/compress`](https://github.com/keelcpp/compress), and [`keelcpp/imagefile`](https://github.com/keelcpp/imagefile) under the `0BSD` license.

## SAST Tools

[![PVS-Studio](https://img.shields.io/badge/PVS--Studio-SAST%20Verified-01a8e5?style=for-the-badge)](https://pvs-studio.com/pvs-studio/?utm_source=website&utm_medium=github&utm_campaign=open_source)

[PVS-Studio](https://pvs-studio.com/pvs-studio/?utm_source=website&utm_medium=github&utm_campaign=open_source) - static code analyzer for Enterprise (C, C++, C#, Go, and Java) and Web (JS and TS) development.

## Capabilities

- **Container & Dataset Parsing (`parse_dicom`, `read_dicom_info`, `is_dicom_bytes`, `is_dicom_file`):**
  - DICOM Part 10 (`128`-byte preamble + `'DICM'` + Group `0002` File Meta Information) and legacy ACR-NEMA streams without preamble.
  - Transfer syntaxes: `Implicit VR Little Endian`, `Explicit VR Little Endian`, `Deflated Explicit VR Little Endian` (RFC 1951 via `keel::compress`), `Explicit VR Big Endian`, `RLE Lossless`, and encapsulated `JPEG` frames (via `keel::imagefile`).
  - Full recursive `SQ` sequence and `(FFFE,E000)` item decoding (explicit and undefined `0xFFFFFFFF` lengths), private vendor tags, and graceful handling of non-conformant trailing padding.
- **Pixel Decoding & Encoding (`decode_dicom_pixels`, `read_dicom_pixels`, `encode_dicom`, `write_dicom`):**
  - `8`-, `16`-, and `32`-bit unsigned and signed samples (including `BitsStored`/`HighBit` two's-complement sign extension), monochrome, interleaved/planar RGB, and multi-frame volumes.
  - Compliant Part 10 `Explicit VR Little Endian` writer with custom metadata injection.
- **Data Dictionary & UIDs (`lookup_tag`, `lookup_keyword`, `generate_uid`):**
  - Built-in NEMA PS3.6 tag dictionary and CSPRNG-backed `2.25.<UUID-decimal>` DICOM UID generator (PS3.5 §B.2).

## CMake Integration

Links as `keel::dicom` (`find_package(keel_dicom)` or `FetchContent`).
