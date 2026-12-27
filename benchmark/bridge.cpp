// Native comparison harness. No third-party implementation embedded.
#include <opencv2/core.hpp>
#include <chrono>
#include <cmath>
#include <cstdint>
#include "vc/core/util/InpaintSurface.hpp"
extern "C" __declspec(dllexport) int fill(float* data, int h, int w, double* ms) {
    if (!data || !ms || h<3 || w<3 || h>128 || w>128) return -1;
    try {
        cv::setNumThreads(1);
        cv::Mat_<cv::Vec3f> a(h,w,reinterpret_cast<cv::Vec3f*>(data));
        auto start=std::chrono::steady_clock::now();
        int count=vc::core::util::inpaintSurfaceHoles(a);
        *ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
        return count;
    } catch(...) {return -2;}
}
