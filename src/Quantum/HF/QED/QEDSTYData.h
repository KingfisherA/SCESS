#pragma once
#include <utility>
#include <vector>

//
//
//The tabulated hydrogen-like self-energy matrix elements that define the model QED operator of Shabaev, Tupitsyn and
//Yerokhin, PRA 88, 012513 (2013), Tables I-V: the functions F_ik(Z) of their Eq. (24),
//   <psi_i| (Sigma(e_i) + Sigma(e_k)) / 2 |psi_k> = (alpha/pi) (alpha Z)^4 / (n_i n_k)^(3/2) F_ik(Z) mc^2,
//for Z = 10, 15, ..., 120, the point nucleus and the extended (Fermi) nucleus.
namespace SCESS::HF::QED {
    //
    //
    enum class STYSymmetry { S, P1, P3, D3, D5 };
    //
    inline constexpr int STY_Z_MIN = 10, STY_Z_MAX = 120, STY_Z_STEP = 5, STY_Z_COUNT = 23;
    //
    struct STYTable {
        //Orbital angular momentum of the states
        int l = 0;
        //The principal quantum numbers (n, n') of each column
        std::vector<std::pair<int, int> > pairs;
        //STY_Z_COUNT rows of one value per column
        std::vector<std::vector<double> > point, extended;
    };
    //
    STYTable MakeSTYTable(int l, std::vector<std::pair<int, int> > pairs, const double *point,
                          const double *extended);
    const STYTable &GetSTYTable(STYSymmetry symmetry);
    //
    //F_{n n'}(Z) for any Z in [STY_Z_MIN, STY_Z_MAX]: the four-point Lagrange interpolation in Z of
    //G = F - delta_l0 (4/3) ln((alpha Z)^-2) through the nearest tabulated values (STY Eqs. 25 and 26). Exact at the
    //tabulated Z. Throws for a Z outside the tables or (n, n') not tabulated.
    double STYSelfEnergyF(STYSymmetry symmetry, int n, int nPrime, double Z, bool extendedNucleus);
    //
    //
}
