#pragma once
#include <functional>
#include <string>
#include <vector>
//
#include "Quantum/CC/Generic/DynamicTensor.h"

//Generation of the coupled cluster equations in spin orbitals for any excitation level.
//
//A term of <Phi_I^A| (H T_k1 ... T_kr)_C |0> (the connected projection onto the m-fold excitations Phi_I^A) is set by
//its skeleton: the block of the normal-ordered Hamiltonian H and, for each cluster operator T_k, how many of its k
//hole and k particle lines connect to H (cluster operators only connect to H, never to each other). Every full Wick
//contraction with the same skeleton gives the same algebraic term up to the distribution of the external labels over
//the vertices, so a skeleton is one term
//    R_I^A += c A[ sum_internal H(...) t_k1(...) ... t_kr(...) ]
//where A antisymmetrises the external labels. With unrestricted sums over antisymmetric tensors the magnitude of c is
//prod_j 1 / (h_j! p_j!) (h_j and p_j lines joining H and T_kj are equivalent) divided by nu! for every set of nu
//identical cluster vertices, and its sign is the parity of one representative full contraction, found by building
//the labelled operator string <0| {projector} {H} {T_k1} ... {T_kr} |0>. The coset sum over the distributions of the
//external labels is folded into the full antisymmetriser: A_coset X = A_full X / prod_groups g!, as X is already
//antisymmetric within the external indices of each vertex.
//
//Conventions: T_k = (1/k!)^2 sum t(i_1 ... i_k, a_1 ... a_k) {a_1^+ ... a_k^+ i_k ... i_1}, the one-body part of H is
//sum f(p, q) {p^+ q} and the two-body part 1/4 sum g(p, q, r, s) {p^+ q^+ s r} with g(p, q, r, s) = <pq||rs>. The
//residual R_I^A = <Phi_I^A| ... |0> with |Phi_I^A> = a_1^+ ... a_m^+ i_m ... i_1 |0> is the coefficient of t_I^A in
//the same convention, so that the amplitudes are updated by t += R / (e_I - e_A).
namespace SCESS::CC::Generic {
    //
    //
    //Whether an index runs over the occupied (hole) or virtual (particle) spin orbitals
    enum class Space : uint8_t { Occupied, Virtual };
    //
    //A block of the normal-ordered Hamiltonian. Its slots are the upper (creation) indices, occupied first, then the
    //lower (annihilation) indices, occupied first: f(p | q) or g(p, q | r, s).
    struct HamiltonianBlock {
        bool twoBody = true;
        //Number of occupied upper and lower slots
        int upperOccupied = 0, lowerOccupied = 0;

        [[nodiscard]] int Slots() const { return twoBody ? 4 : 2; }
        [[nodiscard]] int PerSide() const { return twoBody ? 2 : 1; }
        //The space of every slot in order
        [[nodiscard]] std::vector<Space> SlotSpaces() const;
        [[nodiscard]] std::string Name() const;
        //An index of the block among the 4 one-body and 9 two-body blocks
        [[nodiscard]] int Id() const { return twoBody ? 4 + 3 * upperOccupied + lowerOccupied : 2 * upperOccupied + lowerOccupied; }
    };
    //
    //A cluster operator T_rank of which `holes` hole lines and `particles` particle lines contract with H
    struct ClusterVertex {
        int rank = 0, holes = 0, particles = 0;

        auto operator<=>(const ClusterVertex &) const = default;
    };
    //
    //One term of a projection of rank m
    struct Term {
        //The coefficient, including the sign and 1 / prod_groups g! for the full antisymmetriser
        double coefficient = 0.0;
        HamiltonianBlock h;
        std::vector<ClusterVertex> vertices;
        //The labels of the slots of h and of the (holes..., particles...) indices of each vertex
        Labels hLabels;
        std::vector<Labels> vertexLabels;
        //The m external hole labels then the m external particle labels
        Labels external;
        //The space of every label (indexed by the label)
        std::vector<Space> labelSpace;

        //An einsum-like description, e.g. "+0.5 g(oo|vv)[6,7|4,5] t2[0,1,6,7] ... -> [0,1,2,3]"
        [[nodiscard]] std::string ToString() const;
    };
    //
    //Which terms to generate
    struct GenerationOptions {
        //The rank m of the projection
        int projection = 1;
        //The ranks the cluster operators may have
        std::vector<int> clusterRanks;
        //Include the one-body (Fock) blocks of H
        bool oneBody = true;
        //Include the two-body blocks of H
        bool twoBody = true;
        //Optionally rejects products of cluster operators by their ranks (sorted ascending)
        std::function<bool(const std::vector<int> &ranks)> acceptRanks;
        //Include the terms with no cluster operator (H alone)
        bool allowNoClusters = true;
    };
    //
    //Every term of <Phi_m| (H prod T)_C |0> with the given options
    std::vector<Term> GenerateTerms(const GenerationOptions &options);
    //
    //Prints the terms, one per line
    std::string DumpTerms(const std::vector<Term> &terms);
    //
    //
}
