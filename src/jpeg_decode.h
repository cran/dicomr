// Interface to the libjpeg decoder in jpeg.cpp.
//
// jpeg.cpp includes <jpeglib.h> and no R headers. R's R_ext/Boolean.h
// makes TRUE and FALSE enumerators of Rboolean, and IJG libjpeg 9 (used by
// the CRAN macOS builds) makes them enumerators of its own `boolean` type,
// so the two headers cannot be included in one translation unit.
// Keep R headers out of jpeg.cpp and libjpeg headers out of this file.

#ifndef DICOMR_JPEG_DECODE_H
#define DICOMR_JPEG_DECODE_H

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace dicomr_jpeg {

struct JpegResult {
  std::vector<uint8_t> data;
  int width = 0, height = 0, comps = 0;
  bool rgb_ids = false;
  bool jfif = false;
  bool adobe = false;
  bool raw_ycbcr = false;  // output left in YCbCr
  std::string error;
};

// Decode one 8-bit JPEG baseline/extended codestream. On failure `error`
// is set and `data` is empty.
JpegResult decode_jpeg(const uint8_t* src, size_t n, bool convert_in_libjpeg);

}  // namespace dicomr_jpeg

#endif
