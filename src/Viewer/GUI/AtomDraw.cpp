#include "AtomDraw.h"
#include<glm/glm.hpp>

//
//
namespace SCESS::Viewer {
    //
    //
    glm::mat3 CalculateBondRotMatrix(const glm::vec3 &bondDirNorm, const glm::vec3 &startingDirNorm) {
        glm::vec3 v = glm::cross(bondDirNorm, startingDirNorm);
        float c = glm::dot(bondDirNorm, startingDirNorm);

        glm::mat3 vSkew = {
            0, -v[2], v[1],
            v[2], 0, -v[0],
            -v[1], v[0], 0
        };

        return glm::mat3(1.0f) + vSkew + vSkew * vSkew / (1 + c);
    }
    //
    //
}
