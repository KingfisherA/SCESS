#pragma once

#include<glm/fwd.hpp>
#include<glm/vec3.hpp>

namespace SCESS::Viewer {
    //
    //
    //The rotation taking the z axis (the axis of the cylinder mesh) onto a bond direction; singular when the bond
    //points along -z
    glm::mat3 CalculateBondRotMatrix(const glm::vec3 &bondDirNorm, const glm::vec3 &startingDirNorm);
    //
    //
}
