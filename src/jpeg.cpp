// JPEG baseline/extended (8-bit) decoding through libjpeg (libjpeg-turbo
// or IJG libjpeg). This file must not include any R or Rcpp header: see
// jpeg_decode.h.

#include "jpeg_decode.h"

#include <csetjmp>
#include <cstdio>
#include <jpeglib.h>

namespace dicomr_jpeg {

namespace {

struct JErr {
  struct jpeg_error_mgr pub;
  jmp_buf jb;
  char msg[JMSG_LENGTH_MAX];
};

void jerr_exit(j_common_ptr cinfo) {
  JErr* e = (JErr*) cinfo->err;
  (*cinfo->err->format_message)(cinfo, e->msg);
  longjmp(e->jb, 1);
}

void jerr_silent(j_common_ptr, int) {}

// Decode one JPEG baseline/extended (8-bit) codestream. Colour handling
// mirrors pydicom + Pillow: with no Adobe APP14 marker the samples are
// returned without colour transformation.
//
// libjpeg reports fatal errors through error_exit, which here longjmps back
// to the setjmp below. The function that calls setjmp keeps no C++ objects
// of its own: results go to `res`, which lives in the caller's frame, and
// the error message is copied into it only after the jump.
void decode_jpeg_into(const uint8_t* src, size_t n, bool convert_in_libjpeg,
                             JpegResult& res) {
  struct jpeg_decompress_struct cinfo;
  JErr jerr;
  cinfo.err = jpeg_std_error(&jerr.pub);
  jerr.pub.error_exit = jerr_exit;
  jerr.pub.emit_message = jerr_silent;
  jerr.msg[0] = '\0';
  if (setjmp(jerr.jb)) {
    jpeg_destroy_decompress(&cinfo);
    res.error = jerr.msg[0] ? jerr.msg : "JPEG decoding failed";
    return;
  }
  jpeg_create_decompress(&cinfo);
  // The cast suits both the older non-const and newer const prototypes.
  jpeg_mem_src(&cinfo, (unsigned char*) src, (unsigned long) n);
  jpeg_read_header(&cinfo, TRUE);  // libjpeg's TRUE: no R headers here
  if (cinfo.data_precision != 8) {
    int prec = cinfo.data_precision;
    jpeg_destroy_decompress(&cinfo);
    res.error = "Only 8-bit JPEG is supported (this codestream has " +
                std::to_string(prec) + "-bit precision)";
    return;
  }
  res.jfif = cinfo.saw_JFIF_marker;
  res.adobe = cinfo.saw_Adobe_marker;
  if (cinfo.num_components == 3) {
    int a = cinfo.comp_info[0].component_id, b = cinfo.comp_info[1].component_id,
        c = cinfo.comp_info[2].component_id;
    res.rgb_ids = (a == 82 && b == 71 && c == 66) || (a == 114 && b == 103 && c == 98);
    if (convert_in_libjpeg || cinfo.saw_Adobe_marker) {
      cinfo.out_color_space = JCS_RGB;
      res.raw_ycbcr = false;
    } else {
      cinfo.out_color_space = cinfo.jpeg_color_space;  // no transform
      res.raw_ycbcr = (cinfo.jpeg_color_space == JCS_YCbCr);
    }
  }
  jpeg_start_decompress(&cinfo);
  res.width = (int) cinfo.output_width;
  res.height = (int) cinfo.output_height;
  res.comps = cinfo.output_components;
  size_t stride = (size_t) res.width * (size_t) res.comps;
  res.data.resize(stride * (size_t) res.height);
  uint8_t* base = res.data.data();
  while (cinfo.output_scanline < cinfo.output_height) {
    JSAMPROW row = base + stride * cinfo.output_scanline;
    jpeg_read_scanlines(&cinfo, &row, 1);
  }
  jpeg_finish_decompress(&cinfo);
  jpeg_destroy_decompress(&cinfo);
}

}  // namespace

JpegResult decode_jpeg(const uint8_t* src, size_t n, bool convert_in_libjpeg) {
  JpegResult res;
  decode_jpeg_into(src, n, convert_in_libjpeg, res);
  if (!res.error.empty()) res.data.clear();
  return res;
}

}  // namespace dicomr_jpeg
