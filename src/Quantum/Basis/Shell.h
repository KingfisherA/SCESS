#pragma once
#include <cstddef>
#include <vector>
#include <Eigen/Core>

//
//
namespace SCESS {
    //
    //
    //A contracted shell of Gaussian functions of one angular momentum, as in a basis set file: the primitives
    //r^l exp(-a r^2) of the exponents, with the contraction coefficients of normalised primitives. The integrals
    //(Integrals::Cint) normalise the contraction, so a solid harmonic shell's functions have unit norm, as does the
    //x^l function of a Cartesian shell (whose other functions share its contraction).
    struct Shell {
        int l = 0;
        //Solid harmonic (2l + 1 functions) or Cartesian ((l + 1)(l + 2) / 2 functions)
        bool pure = true;
        std::vector<double> exponents, coefficients;
        //Centre (bohr) and the index of the atom it is on
        Eigen::Vector3d centre = Eigen::Vector3d::Zero();
        size_t atom = 0;

        [[nodiscard]] size_t size() const { return pure ? 2 * l + 1 : (l + 1) * (l + 2) / 2; }
        [[nodiscard]] size_t nprim() const { return exponents.size(); }
    };
    //
    //
}
