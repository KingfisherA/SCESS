#include <Quantum/Q_PCH.h>
#include <cmath>
#include <stdexcept>
#include <fmt/format.h>
//
#include "QEDSTYData.h"
#include "Quantum/HF/DHF.h"

//
//
namespace SCESS::HF::QED {
    //
    //
    STYTable MakeSTYTable(int l, std::vector<std::pair<int, int> > pairs, const double *point,
                          const double *extended) {
        STYTable table;
        table.l = l;
        const size_t nCols = pairs.size();
        table.pairs = std::move(pairs);
        for (int z = 0; z < STY_Z_COUNT; z++) {
            table.point.emplace_back(point + z * nCols, point + (z + 1) * nCols);
            table.extended.emplace_back(extended + z * nCols, extended + (z + 1) * nCols);
        }
        return table;
    }
    //
    //
    double STYSelfEnergyF(STYSymmetry symmetry, int n, int nPrime, double Z, bool extendedNucleus) {
        if (Z < STY_Z_MIN - 1e-9 || Z > STY_Z_MAX + 1e-9)
            throw std::out_of_range(fmt::format("The model QED operator is tabulated for {} <= Z <= {}, not Z = {}",
                                                STY_Z_MIN, STY_Z_MAX, Z));
        const STYTable &table = GetSTYTable(symmetry);
        if (n > nPrime)
            std::swap(n, nPrime);
        const auto it = std::find(table.pairs.begin(), table.pairs.end(), std::make_pair(n, nPrime));
        if (it == table.pairs.end())
            throw std::out_of_range(fmt::format("No tabulated self-energy matrix element F_{}{}", n, nPrime));
        const size_t col = it - table.pairs.begin();
        const auto &rows = extendedNucleus ? table.extended : table.point;

        //The low-Z logarithm of the s states, which the polynomial interpolation does not represent well
        auto Log = [&](double z) {
            if (table.l != 0)
                return 0.0;
            const double alphaZ = z / SPEED_OF_LIGHT;
            return 4.0 / 3.0 * std::log(1.0 / (alphaZ * alphaZ));
        };

        //Exactly at a tabulated Z
        const double position = (Z - STY_Z_MIN) / STY_Z_STEP;
        const int nearest = (int) std::lround(position);
        if (std::abs(position - nearest) < 1e-12)
            return rows[nearest][col];

        //The four nodes around Z (three or two on one side at the ends of the table)
        const int first = std::clamp((int) std::floor(position) - 1, 0, STY_Z_COUNT - 4);
        double result = 0.0;
        for (int i = first; i < first + 4; i++) {
            const double Zi = STY_Z_MIN + STY_Z_STEP * i;
            double weight = 1.0;
            for (int j = first; j < first + 4; j++)
                if (j != i) {
                    const double Zj = STY_Z_MIN + STY_Z_STEP * j;
                    weight *= (Z - Zj) / (Zi - Zj);
                }
            result += weight * (rows[i][col] - Log(Zi));
        }
        return result + Log(Z);
    }
    //
    //
}
