#include "Quantum/CC/Generic/Diagrams.h"
//
#include <algorithm>
#include <map>
#include <sstream>
#include <stdexcept>

namespace SCESS::CC::Generic {
    //
    //
    namespace {
        double Factorial(int n) {
            double f = 1.0;
            for (int i = 2; i <= n; i++)
                f *= i;
            return f;
        }

        //A second-quantised operator of the string whose full contraction gives a term's sign
        struct Operator {
            Label label;
            bool dagger;
        };

        //The parity of the full contraction of ops pairing the two operators of every label: the parity of the
        //permutation bringing each pair next to each other, in their original order
        double ContractionSign(const std::vector<Operator> &ops, const std::vector<Space> &labelSpace) {
            std::map<Label, std::vector<int> > positions;
            for (int p = 0; p < (int) ops.size(); p++)
                positions[ops[p].label].push_back(p);
            std::vector<std::pair<int, int> > pairs;
            for (const auto &[label, pos]: positions) {
                if (pos.size() != 2)
                    throw std::logic_error("GenerateTerms: a label does not appear exactly twice");
                //The left operator must be a quasi-annihilator: a creator of an occupied orbital or an annihilator
                //of a virtual one
                const Operator &left = ops[pos[0]];
                const bool quasiAnnihilator = labelSpace[label] == Space::Occupied ? left.dagger : !left.dagger;
                if (!quasiAnnihilator || ops[pos[1]].dagger == left.dagger)
                    throw std::logic_error("GenerateTerms: a contraction vanishes");
                pairs.emplace_back(pos[0], pos[1]);
            }
            std::sort(pairs.begin(), pairs.end());
            std::vector<int> sequence;
            for (const auto &[l, r]: pairs) {
                sequence.push_back(l);
                sequence.push_back(r);
            }
            int inversions = 0;
            for (size_t i = 0; i < sequence.size(); i++)
                for (size_t j = i + 1; j < sequence.size(); j++)
                    inversions += sequence[i] > sequence[j];
            return inversions % 2 ? -1.0 : 1.0;
        }

        //Builds the term of a skeleton (h with the vertices) for a projection of rank m
        Term MakeTerm(const HamiltonianBlock &h, const std::vector<ClusterVertex> &vertices, int m) {
            Term term;
            term.h = h;
            term.vertices = vertices;
            for (int x = 0; x < m; x++)
                term.labelSpace.push_back(Space::Occupied);
            for (int x = 0; x < m; x++)
                term.labelSpace.push_back(Space::Virtual);
            for (int x = 0; x < 2 * m; x++)
                term.external.push_back(x);
            const auto newLabel = [&term](Space space) {
                term.labelSpace.push_back(space);
                return (Label) term.labelSpace.size() - 1;
            };

            int nextHole = 0, nextParticle = m;
            const int perSide = h.PerSide();
            //H: upper occupied slots (internal holes), upper virtual (external particles), lower occupied (external
            //holes), lower virtual (internal particles)
            Labels upperOcc, upperVirt, lowerOcc, lowerVirt;
            for (int s = 0; s < h.upperOccupied; s++)
                upperOcc.push_back(newLabel(Space::Occupied));
            for (int s = h.upperOccupied; s < perSide; s++)
                upperVirt.push_back(nextParticle++);
            for (int s = 0; s < h.lowerOccupied; s++)
                lowerOcc.push_back(nextHole++);
            for (int s = h.lowerOccupied; s < perSide; s++)
                lowerVirt.push_back(newLabel(Space::Virtual));
            term.hLabels = upperOcc;
            term.hLabels.insert(term.hLabels.end(), upperVirt.begin(), upperVirt.end());
            term.hLabels.insert(term.hLabels.end(), lowerOcc.begin(), lowerOcc.end());
            term.hLabels.insert(term.hLabels.end(), lowerVirt.begin(), lowerVirt.end());

            //Vertices: their external holes and particles first, then those joined to H, in order
            size_t nextUpperOcc = 0, nextLowerVirt = 0;
            double weight = 1.0;
            std::vector<int> holeGroups = {h.lowerOccupied}, particleGroups = {perSide - h.upperOccupied};
            for (const ClusterVertex &v: vertices) {
                Labels holes, particles;
                for (int s = 0; s < v.rank - v.holes; s++)
                    holes.push_back(nextHole++);
                for (int s = 0; s < v.holes; s++)
                    holes.push_back(upperOcc.at(nextUpperOcc++));
                for (int s = 0; s < v.rank - v.particles; s++)
                    particles.push_back(nextParticle++);
                for (int s = 0; s < v.particles; s++)
                    particles.push_back(lowerVirt.at(nextLowerVirt++));
                Labels labels = holes;
                labels.insert(labels.end(), particles.begin(), particles.end());
                term.vertexLabels.push_back(labels);
                weight /= Factorial(v.holes) * Factorial(v.particles);
                holeGroups.push_back(v.rank - v.holes);
                particleGroups.push_back(v.rank - v.particles);
            }
            if (nextHole != m || nextParticle != 2 * m || nextUpperOcc != upperOcc.size() ||
                nextLowerVirt != lowerVirt.size())
                throw std::logic_error("GenerateTerms: inconsistent skeleton");

            //1 / nu! for identical vertices (the vertices are sorted)
            for (size_t a = 0; a < vertices.size();) {
                size_t b = a;
                while (b < vertices.size() && vertices[b] == vertices[a])
                    b++;
                weight /= Factorial((int) (b - a));
                a = b;
            }
            //The coset antisymmetriser as the full one
            for (int g: holeGroups)
                weight /= Factorial(g);
            for (int g: particleGroups)
                weight /= Factorial(g);

            //The operator string <0| i_0^+ ... i_(m-1)^+ a_(m-1) ... a_0 {H} {T} ... |0>
            std::vector<Operator> ops;
            for (int x = 0; x < m; x++)
                ops.push_back({x, true});
            for (int x = m - 1; x >= 0; x--)
                ops.push_back({m + x, false});
            //{p^+ q} or {p^+ q^+ s r}
            for (int s = 0; s < perSide; s++)
                ops.push_back({term.hLabels[s], true});
            for (int s = 2 * perSide - 1; s >= perSide; s--)
                ops.push_back({term.hLabels[s], false});
            //{a_1^+ ... a_k^+ i_k ... i_1}
            for (size_t j = 0; j < vertices.size(); j++) {
                const int k = vertices[j].rank;
                const Labels &labels = term.vertexLabels[j];
                for (int s = 0; s < k; s++)
                    ops.push_back({labels[k + s], true});
                for (int s = k - 1; s >= 0; s--)
                    ops.push_back({labels[s], false});
            }
            term.coefficient = ContractionSign(ops, term.labelSpace) * weight;
            return term;
        }

        void EnumerateVertices(const std::vector<ClusterVertex> &candidates, size_t first, int holesLeft,
                               int particlesLeft, std::vector<ClusterVertex> &chosen,
                               const std::function<void(const std::vector<ClusterVertex> &)> &onComplete) {
            if (holesLeft == 0 && particlesLeft == 0) {
                onComplete(chosen);
                return;
            }
            for (size_t c = first; c < candidates.size(); c++) {
                const ClusterVertex &v = candidates[c];
                if (v.holes > holesLeft || v.particles > particlesLeft)
                    continue;
                chosen.push_back(v);
                EnumerateVertices(candidates, c, holesLeft - v.holes, particlesLeft - v.particles, chosen, onComplete);
                chosen.pop_back();
            }
        }
    }
    //
    //
    std::vector<Space> HamiltonianBlock::SlotSpaces() const {
        std::vector<Space> spaces;
        const int perSide = PerSide();
        for (int s = 0; s < perSide; s++)
            spaces.push_back(s < upperOccupied ? Space::Occupied : Space::Virtual);
        for (int s = 0; s < perSide; s++)
            spaces.push_back(s < lowerOccupied ? Space::Occupied : Space::Virtual);
        return spaces;
    }
    //
    std::string HamiltonianBlock::Name() const {
        std::string name = twoBody ? "g(" : "f(";
        const std::vector<Space> spaces = SlotSpaces();
        for (int s = 0; s < Slots(); s++) {
            if (s == PerSide())
                name += '|';
            name += spaces[s] == Space::Occupied ? 'o' : 'v';
        }
        return name + ')';
    }
    //
    std::string Term::ToString() const {
        std::ostringstream out;
        const auto list = [&out](const Labels &labels) {
            out << '[';
            for (size_t i = 0; i < labels.size(); i++)
                out << (i ? "," : "") << labels[i];
            out << ']';
        };
        out << (coefficient >= 0 ? "+" : "") << coefficient << ' ' << h.Name();
        list(hLabels);
        for (size_t j = 0; j < vertices.size(); j++) {
            out << " t" << vertices[j].rank;
            list(vertexLabels[j]);
        }
        out << " -> ";
        list(external);
        return out.str();
    }
    //
    std::vector<Term> GenerateTerms(const GenerationOptions &options) {
        const int m = options.projection;
        std::vector<HamiltonianBlock> blocks;
        if (options.oneBody)
            for (int uo = 0; uo <= 1; uo++)
                for (int lo = 0; lo <= 1; lo++)
                    blocks.push_back({false, uo, lo});
        if (options.twoBody)
            for (int uo = 0; uo <= 2; uo++)
                for (int lo = 0; lo <= 2; lo++)
                    blocks.push_back({true, uo, lo});

        std::vector<Term> terms;
        for (const HamiltonianBlock &h: blocks) {
            const int perSide = h.PerSide();
            //Lines of H joined to cluster operators (holes from its occupied upper slots, particles from its virtual
            //lower slots) and external lines
            const int hA = h.upperOccupied, pA = perSide - h.lowerOccupied;
            const int hE = h.lowerOccupied, pE = perSide - h.upperOccupied;
            if (hE > m || pE > m)
                continue;

            std::vector<ClusterVertex> candidates;
            for (int k: options.clusterRanks)
                for (int holes = 0; holes <= std::min(k, hA); holes++)
                    for (int particles = 0; particles <= std::min(k, pA); particles++)
                        if (holes + particles >= 1)
                            candidates.push_back({k, holes, particles});
            std::sort(candidates.begin(), candidates.end());

            std::vector<ClusterVertex> chosen;
            EnumerateVertices(candidates, 0, hA, pA, chosen, [&](const std::vector<ClusterVertex> &vertices) {
                if (vertices.empty() && !options.allowNoClusters)
                    return;
                int externalHoles = hE, externalParticles = pE;
                std::vector<int> ranks;
                for (const ClusterVertex &v: vertices) {
                    externalHoles += v.rank - v.holes;
                    externalParticles += v.rank - v.particles;
                    ranks.push_back(v.rank);
                }
                if (externalHoles != m || externalParticles != m)
                    return;
                std::sort(ranks.begin(), ranks.end());
                if (options.acceptRanks && !options.acceptRanks(ranks))
                    return;
                terms.push_back(MakeTerm(h, vertices, m));
            });
        }
        return terms;
    }
    //
    std::string DumpTerms(const std::vector<Term> &terms) {
        std::string out;
        for (const Term &term: terms)
            out += term.ToString() + '\n';
        return out;
    }
    //
    //
}
