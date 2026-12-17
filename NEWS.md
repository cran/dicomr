# dicomr 0.1.1

* Fixed installation on macOS with IJG libjpeg 9 (as used by CRAN):
  `TRUE` and `FALSE` from R's headers clashed with libjpeg's `boolean`
  type. The libjpeg code now lives in its own source file that includes
  no R headers.

# dicomr 0.1.0

* First release: read and write DICOM files, keyword and tag access, the
  full PS3.6 data dictionary, pixel decoding (uncompressed, RLE Lossless,
  8-bit JPEG Baseline and Extended), ultrasound region calibration and
  frame timing, and a cross-check against 'pydicom'.
