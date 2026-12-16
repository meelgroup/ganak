// SPDX-License-Identifier: MIT
#pragma once
#include "../api.hpp"

namespace Structural {
// The image of the solution space under coordinate projection. Once each
// independent axis has a value, every visible bit is fixed. Hidden bits
// may have several extensions and are intentionally absent.
struct AffineImage {
    unsigned rank=0;
    bool inconsistent=false;
    std::vector<std::vector<unsigned>> support;
    std::vector<bool> offset;
};
std::optional<AffineImage> affine_image(unsigned n,const Clauses& clauses,
    const std::vector<bool>& show,Deadline end);
}
