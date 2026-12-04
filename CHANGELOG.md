# Changelog

All notable changes to `keelcpp/dicom` are documented in this file.

## [1.0.0] - 2026-12-04

### Added
- Initial `1.0.0` release of `keel::dicom` (`<keel/dicom.h>`):
  - DICOM Part 10 and ACR-NEMA format detection (`is_dicom_bytes`, `is_dicom_file`).
  - Hierarchical dataset parser (`parse_dicom`, `read_dicom_info`) supporting Implicit/Explicit VR Little Endian, Explicit VR Big Endian, Deflated Explicit VR Little Endian, recursive `SQ` sequences, and encapsulated pixel fragments.
  - Multi-frame monochrome and RGB pixel decoder (`decode_dicom_pixels`, `read_dicom_pixels`) supporting uncompressed 8/16/32-bit signed/unsigned, DICOM RLE Lossless, and encapsulated JPEG frames.
  - Part 10 Explicit VR Little Endian encoder (`encode_dicom`, `write_dicom`), NEMA PS3.6 tag dictionary (`lookup_tag`, `lookup_keyword`), and `2.25.*` CSPRNG UID generator (`generate_uid`).
