#include "keel/dicom.h"

#include "keel/algo.h"

namespace keel::dicom {

namespace {

// Sorted ascending by Tag::packed() for O(log N) binary search.
constexpr TagDictEntry kTagDict[] = {
    // Group 0002 — File Meta Information
    {{0x0002u, 0x0000u}, Vr::Ul, "FileMetaInformationGroupLength"},
    {{0x0002u, 0x0001u}, Vr::Ob, "FileMetaInformationVersion"},
    {{0x0002u, 0x0002u}, Vr::Ui, "MediaStorageSOPClassUID"},
    {{0x0002u, 0x0003u}, Vr::Ui, "MediaStorageSOPInstanceUID"},
    {{0x0002u, 0x0010u}, Vr::Ui, "TransferSyntaxUID"},
    {{0x0002u, 0x0012u}, Vr::Ui, "ImplementationClassUID"},
    {{0x0002u, 0x0013u}, Vr::Sh, "ImplementationVersionName"},
    {{0x0002u, 0x0016u}, Vr::Ae, "SourceApplicationEntityTitle"},

    // Group 0008 — General / Study / Series / Image Identification
    {{0x0008u, 0x0000u}, Vr::Ul, "IdentifyingGroupLength"},
    {{0x0008u, 0x0005u}, Vr::Cs, "SpecificCharacterSet"},
    {{0x0008u, 0x0008u}, Vr::Cs, "ImageType"},
    {{0x0008u, 0x0012u}, Vr::Da, "InstanceCreationDate"},
    {{0x0008u, 0x0013u}, Vr::Tm, "InstanceCreationTime"},
    {{0x0008u, 0x0016u}, Vr::Ui, "SOPClassUID"},
    {{0x0008u, 0x0018u}, Vr::Ui, "SOPInstanceUID"},
    {{0x0008u, 0x0020u}, Vr::Da, "StudyDate"},
    {{0x0008u, 0x0021u}, Vr::Da, "SeriesDate"},
    {{0x0008u, 0x0022u}, Vr::Da, "AcquisitionDate"},
    {{0x0008u, 0x0023u}, Vr::Da, "ContentDate"},
    {{0x0008u, 0x002Au}, Vr::Dt, "AcquisitionDateTime"},
    {{0x0008u, 0x0030u}, Vr::Tm, "StudyTime"},
    {{0x0008u, 0x0031u}, Vr::Tm, "SeriesTime"},
    {{0x0008u, 0x0032u}, Vr::Tm, "AcquisitionTime"},
    {{0x0008u, 0x0033u}, Vr::Tm, "ContentTime"},
    {{0x0008u, 0x0050u}, Vr::Sh, "AccessionNumber"},
    {{0x0008u, 0x0060u}, Vr::Cs, "Modality"},
    {{0x0008u, 0x0064u}, Vr::Cs, "ConversionType"},
    {{0x0008u, 0x0068u}, Vr::Cs, "PresentationIntentType"},
    {{0x0008u, 0x0070u}, Vr::Lo, "Manufacturer"},
    {{0x0008u, 0x0080u}, Vr::Lo, "InstitutionName"},
    {{0x0008u, 0x0081u}, Vr::St, "InstitutionAddress"},
    {{0x0008u, 0x0090u}, Vr::Pn, "ReferringPhysicianName"},
    {{0x0008u, 0x1010u}, Vr::Sh, "StationName"},
    {{0x0008u, 0x1030u}, Vr::Lo, "StudyDescription"},
    {{0x0008u, 0x103Eu}, Vr::Lo, "SeriesDescription"},
    {{0x0008u, 0x1040u}, Vr::Lo, "InstitutionalDepartmentName"},
    {{0x0008u, 0x1050u}, Vr::Pn, "PerformingPhysicianName"},
    {{0x0008u, 0x1070u}, Vr::Pn, "OperatorsName"},
    {{0x0008u, 0x1090u}, Vr::Lo, "ManufacturerModelName"},
    {{0x0008u, 0x1140u}, Vr::Sq, "ReferencedImageSequence"},

    // Group 0010 — Patient / Component (DICONDE)
    {{0x0010u, 0x0000u}, Vr::Ul, "PatientGroupLength"},
    {{0x0010u, 0x0010u}, Vr::Pn, "PatientName"},
    {{0x0010u, 0x0020u}, Vr::Lo, "PatientID"},
    {{0x0010u, 0x0030u}, Vr::Da, "PatientBirthDate"},
    {{0x0010u, 0x0032u}, Vr::Tm, "PatientBirthTime"},
    {{0x0010u, 0x0040u}, Vr::Cs, "PatientSex"},
    {{0x0010u, 0x1010u}, Vr::As, "PatientAge"},
    {{0x0010u, 0x1020u}, Vr::Ds, "PatientSize"},
    {{0x0010u, 0x1030u}, Vr::Ds, "PatientWeight"},
    {{0x0010u, 0x4000u}, Vr::Lt, "PatientComments"},

    // Group 0014 — DICONDE Industrial NDT Elements
    {{0x0014u, 0x0023u}, Vr::St, "CADFileFormat"},
    {{0x0014u, 0x0024u}, Vr::St, "ComponentReferenceSystem"},
    {{0x0014u, 0x0025u}, Vr::Lo, "ComponentManufacturingProcedure"},
    {{0x0014u, 0x0028u}, Vr::Lo, "ComponentManufacturer"},
    {{0x0014u, 0x0030u}, Vr::Ds, "MaterialThickness"},
    {{0x0014u, 0x0032u}, Vr::Ds, "MaterialPipeDiameter"},
    {{0x0014u, 0x0042u}, Vr::Lo, "MaterialGrade"},
    {{0x0014u, 0x2002u}, Vr::Cs, "ScannerId"},
    {{0x0014u, 0x3011u}, Vr::Ds, "DarkCurrentCounts"},
    {{0x0014u, 0x3012u}, Vr::Cs, "GainCorrectionReference"},

    // Group 0018 — Acquisition
    {{0x0018u, 0x0000u}, Vr::Ul, "AcquisitionGroupLength"},
    {{0x0018u, 0x0010u}, Vr::Lo, "ContrastBolusAgent"},
    {{0x0018u, 0x0015u}, Vr::Cs, "BodyPartExamined"},
    {{0x0018u, 0x0050u}, Vr::Ds, "SliceThickness"},
    {{0x0018u, 0x0060u}, Vr::Ds, "KVP"},
    {{0x0018u, 0x0080u}, Vr::Ds, "RepetitionTime"},
    {{0x0018u, 0x0081u}, Vr::Ds, "EchoTime"},
    {{0x0018u, 0x0088u}, Vr::Ds, "SpacingBetweenSlices"},
    {{0x0018u, 0x1000u}, Vr::Lo, "DeviceSerialNumber"},
    {{0x0018u, 0x1020u}, Vr::Lo, "SoftwareVersions"},
    {{0x0018u, 0x1030u}, Vr::Lo, "ProtocolName"},
    {{0x0018u, 0x1050u}, Vr::Ds, "SpatialResolution"},
    {{0x0018u, 0x1063u}, Vr::Ds, "FrameTime"},
    {{0x0018u, 0x1110u}, Vr::Ds, "DistanceSourceToDetector"},
    {{0x0018u, 0x1111u}, Vr::Ds, "DistanceSourceToPatient"},
    {{0x0018u, 0x1150u}, Vr::Is, "ExposureTime"},
    {{0x0018u, 0x1151u}, Vr::Is, "XRayTubeCurrent"},
    {{0x0018u, 0x1152u}, Vr::Is, "Exposure"},
    {{0x0018u, 0x1164u}, Vr::Ds, "ImagerPixelSpacing"},
    {{0x0018u, 0x5100u}, Vr::Cs, "PatientPosition"},
    {{0x0018u, 0x7004u}, Vr::Cs, "DetectorType"},
    {{0x0018u, 0x700Au}, Vr::Sh, "DetectorID"},

    // Group 0020 — Relationship / Geometry
    {{0x0020u, 0x0000u}, Vr::Ul, "RelationshipGroupLength"},
    {{0x0020u, 0x000Du}, Vr::Ui, "StudyInstanceUID"},
    {{0x0020u, 0x000Eu}, Vr::Ui, "SeriesInstanceUID"},
    {{0x0020u, 0x0010u}, Vr::Sh, "StudyID"},
    {{0x0020u, 0x0011u}, Vr::Is, "SeriesNumber"},
    {{0x0020u, 0x0012u}, Vr::Is, "AcquisitionNumber"},
    {{0x0020u, 0x0013u}, Vr::Is, "InstanceNumber"},
    {{0x0020u, 0x0020u}, Vr::Cs, "PatientOrientation"},
    {{0x0020u, 0x0032u}, Vr::Ds, "ImagePositionPatient"},
    {{0x0020u, 0x0037u}, Vr::Ds, "ImageOrientationPatient"},
    {{0x0020u, 0x0052u}, Vr::Ui, "FrameOfReferenceUID"},
    {{0x0020u, 0x1040u}, Vr::Lo, "PositionReferenceIndicator"},
    {{0x0020u, 0x1041u}, Vr::Ds, "SliceLocation"},
    {{0x0020u, 0x4000u}, Vr::Lt, "ImageComments"},

    // Group 0028 — Image Presentation
    {{0x0028u, 0x0000u}, Vr::Ul, "ImagePresentationGroupLength"},
    {{0x0028u, 0x0002u}, Vr::Us, "SamplesPerPixel"},
    {{0x0028u, 0x0004u}, Vr::Cs, "PhotometricInterpretation"},
    {{0x0028u, 0x0006u}, Vr::Us, "PlanarConfiguration"},
    {{0x0028u, 0x0008u}, Vr::Is, "NumberOfFrames"},
    {{0x0028u, 0x0009u}, Vr::At, "FrameIncrementPointer"},
    {{0x0028u, 0x0010u}, Vr::Us, "Rows"},
    {{0x0028u, 0x0011u}, Vr::Us, "Columns"},
    {{0x0028u, 0x0030u}, Vr::Ds, "PixelSpacing"},
    {{0x0028u, 0x0034u}, Vr::Is, "PixelAspectRatio"},
    {{0x0028u, 0x0100u}, Vr::Us, "BitsAllocated"},
    {{0x0028u, 0x0101u}, Vr::Us, "BitsStored"},
    {{0x0028u, 0x0102u}, Vr::Us, "HighBit"},
    {{0x0028u, 0x0103u}, Vr::Us, "PixelRepresentation"},
    {{0x0028u, 0x0106u}, Vr::Us, "SmallestImagePixelValue"},
    {{0x0028u, 0x0107u}, Vr::Us, "LargestImagePixelValue"},
    {{0x0028u, 0x1050u}, Vr::Ds, "WindowCenter"},
    {{0x0028u, 0x1051u}, Vr::Ds, "WindowWidth"},
    {{0x0028u, 0x1052u}, Vr::Ds, "RescaleIntercept"},
    {{0x0028u, 0x1053u}, Vr::Ds, "RescaleSlope"},
    {{0x0028u, 0x1054u}, Vr::Lo, "RescaleType"},
    {{0x0028u, 0x1101u}, Vr::Us, "RedPaletteColorLookupTableDescriptor"},
    {{0x0028u, 0x1102u}, Vr::Us, "GreenPaletteColorLookupTableDescriptor"},
    {{0x0028u, 0x1103u}, Vr::Us, "BluePaletteColorLookupTableDescriptor"},
    {{0x0028u, 0x1201u}, Vr::Ow, "RedPaletteColorLookupTableData"},
    {{0x0028u, 0x1202u}, Vr::Ow, "GreenPaletteColorLookupTableData"},
    {{0x0028u, 0x1203u}, Vr::Ow, "BluePaletteColorLookupTableData"},
    {{0x0028u, 0x2110u}, Vr::Cs, "LossyImageCompression"},

    // Group 0040 — Procedure Step
    {{0x0040u, 0x0244u}, Vr::Da, "PerformedProcedureStepStartDate"},
    {{0x0040u, 0x0245u}, Vr::Tm, "PerformedProcedureStepStartTime"},
    {{0x0040u, 0x0254u}, Vr::Lo, "PerformedProcedureStepDescription"},

    // Group 0088 — Storage Media / Icon Image
    {{0x0088u, 0x0200u}, Vr::Sq, "IconImageSequence"},

    // Group 2020 — Print Image Box
    {{0x2020u, 0x0010u}, Vr::Us, "ImageBoxPosition"},
    {{0x2020u, 0x0020u}, Vr::Cs, "Polarity"},
    {{0x2020u, 0x0110u}, Vr::Sq, "BasicGrayscaleImageSequence"},
    {{0x2020u, 0x0111u}, Vr::Sq, "BasicColorImageSequence"},

    // Group 7FE0 — Pixel Data
    {{0x7FE0u, 0x0000u}, Vr::Ul, "PixelDataGroupLength"},
    {{0x7FE0u, 0x0010u}, Vr::Ow, "PixelData"},

    // Group FFFC — Trailing Padding
    {{0xFFFCu, 0xFFFCu}, Vr::Ob, "DataSetTrailingPadding"},
};

constexpr usize kTagDictCount = sizeof(kTagDict) / sizeof(kTagDict[0]);

constexpr u16 pack2(char a, char b) noexcept {
    return (as<u16>(as<u8>(a)) << 8u) | as<u16>(as<u8>(b));
}

} // namespace

Vr vr_from_chars(char c0, char c1) noexcept {
    switch (pack2(c0, c1)) {
        case pack2('A', 'E'): return Vr::Ae;
        case pack2('A', 'S'): return Vr::As;
        case pack2('A', 'T'): return Vr::At;
        case pack2('C', 'S'): return Vr::Cs;
        case pack2('D', 'A'): return Vr::Da;
        case pack2('D', 'S'): return Vr::Ds;
        case pack2('D', 'T'): return Vr::Dt;
        case pack2('F', 'L'): return Vr::Fl;
        case pack2('F', 'D'): return Vr::Fd;
        case pack2('I', 'S'): return Vr::Is;
        case pack2('L', 'O'): return Vr::Lo;
        case pack2('L', 'T'): return Vr::Lt;
        case pack2('O', 'B'): return Vr::Ob;
        case pack2('O', 'D'): return Vr::Od;
        case pack2('O', 'F'): return Vr::Of;
        case pack2('O', 'L'): return Vr::Ol;
        case pack2('O', 'V'): return Vr::Ov;
        case pack2('O', 'W'): return Vr::Ow;
        case pack2('P', 'N'): return Vr::Pn;
        case pack2('S', 'H'): return Vr::Sh;
        case pack2('S', 'L'): return Vr::Sl;
        case pack2('S', 'Q'): return Vr::Sq;
        case pack2('S', 'S'): return Vr::Ss;
        case pack2('S', 'T'): return Vr::St;
        case pack2('S', 'V'): return Vr::Sv;
        case pack2('T', 'M'): return Vr::Tm;
        case pack2('U', 'C'): return Vr::Uc;
        case pack2('U', 'I'): return Vr::Ui;
        case pack2('U', 'L'): return Vr::Ul;
        case pack2('U', 'N'): return Vr::Un;
        case pack2('U', 'R'): return Vr::Ur;
        case pack2('U', 'S'): return Vr::Us;
        case pack2('U', 'T'): return Vr::Ut;
        case pack2('U', 'V'): return Vr::Uv;
        default:              return Vr::Unknown;
    }
}

StringRef vr_to_string(Vr vr) noexcept {
    switch (vr) {
        case Vr::Ae: return "AE";
        case Vr::As: return "AS";
        case Vr::At: return "AT";
        case Vr::Cs: return "CS";
        case Vr::Da: return "DA";
        case Vr::Ds: return "DS";
        case Vr::Dt: return "DT";
        case Vr::Fl: return "FL";
        case Vr::Fd: return "FD";
        case Vr::Is: return "IS";
        case Vr::Lo: return "LO";
        case Vr::Lt: return "LT";
        case Vr::Ob: return "OB";
        case Vr::Od: return "OD";
        case Vr::Of: return "OF";
        case Vr::Ol: return "OL";
        case Vr::Ov: return "OV";
        case Vr::Ow: return "OW";
        case Vr::Pn: return "PN";
        case Vr::Sh: return "SH";
        case Vr::Sl: return "SL";
        case Vr::Sq: return "SQ";
        case Vr::Ss: return "SS";
        case Vr::St: return "ST";
        case Vr::Sv: return "SV";
        case Vr::Tm: return "TM";
        case Vr::Uc: return "UC";
        case Vr::Ui: return "UI";
        case Vr::Ul: return "UL";
        case Vr::Un: return "UN";
        case Vr::Ur: return "UR";
        case Vr::Us: return "US";
        case Vr::Ut: return "UT";
        case Vr::Uv: return "UV";
        case Vr::Unknown: return "UN";
    }
    return "UN";
}

bool vr_uses_explicit_32bit_length(Vr vr) noexcept {
    switch (vr) {
        case Vr::Ob:
        case Vr::Od:
        case Vr::Of:
        case Vr::Ol:
        case Vr::Ov:
        case Vr::Ow:
        case Vr::Sq:
        case Vr::Sv:
        case Vr::Uc:
        case Vr::Un:
        case Vr::Ur:
        case Vr::Ut:
        case Vr::Uv:
            return true;
        default:
            return false;
    }
}

bool vr_is_string(Vr vr) noexcept {
    switch (vr) {
        case Vr::Ae:
        case Vr::As:
        case Vr::Cs:
        case Vr::Da:
        case Vr::Ds:
        case Vr::Dt:
        case Vr::Is:
        case Vr::Lo:
        case Vr::Lt:
        case Vr::Pn:
        case Vr::Sh:
        case Vr::St:
        case Vr::Tm:
        case Vr::Uc:
        case Vr::Ui:
        case Vr::Ur:
        case Vr::Ut:
            return true;
        default:
            return false;
    }
}

const TagDictEntry* lookup_tag(Tag tag) noexcept {
    const u32 target = tag.packed();
    usize lo = 0u;
    usize hi = kTagDictCount;
    while (lo < hi) {
        const usize mid = lo + (hi - lo) / 2u;
        const u32 cur = kTagDict[mid].tag.packed();
        if (cur < target) {
            lo = mid + 1u;
        } else if (cur > target) {
            hi = mid;
        } else {
            return &kTagDict[mid];
        }
    }
    return nullptr;
}

const TagDictEntry* lookup_keyword(StringRef keyword) noexcept {
    if (keyword.empty()) {
        return nullptr;
    }
    for (usize i = 0u; i < kTagDictCount; ++i) {
        if (kTagDict[i].keyword.equals_ignore_ascii_case(keyword)) {
            return &kTagDict[i];
        }
    }
    return nullptr;
}

} // namespace keel::dicom
