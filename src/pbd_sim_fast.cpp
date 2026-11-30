// pbd_sim_fast.cpp
//
// Fast simulation of the protracted birth-death process (the exact process of pbd_sim(), not the
// coalescent point process approximation of pbd_sim_cpp()), returning the tree of one sampled
// representative per extant species. Used to make the training trees of PBD_NN().
//
// The process (as in pbd_sim(); pars = c(b_g, la, b_i, mu_g, mu_i)):
//   a good species initiates an incipient species at rate b_g; the daughter belongs to the species
//     of the parent (species label);
//   an incipient species completes speciation at rate la: it becomes a good species with a new
//     label; its existing daughters keep the label they had;
//   an incipient species initiates an incipient species at rate b_i (the daughter gets the label of
//     the parent at that moment);
//   good and incipient species go extinct at rates mu_g and mu_i.
// Crown: as pbd_sim(), lineage 1 is a good species (label 1) and lineage 2 is an incipient daughter
// of lineage 1 (label 1), both born at time 0. The two crown lineages evolve independently.
//
// cond = 0 ("sampled", for the training trees): side 1 and side 2 must both have extant lineages and
//   each side must have at least one sampled representative, so that the root of the sampled tree is
//   the crown (time 0). Both sides are simulated again if the representatives fail this.
// cond = 1 ("pbd_sim"): the conditioning of pbd_sim(): side 1 has extant lineages, side 2 has an
//   extant lineage of a species that arose on side 2 (checkgood()); each side is repeated on its own.
//   The sampled tree can then lose its crown (its root is younger than age); the tree is returned anyway.
//   Used to compare this simulator with pbd_sim().
//
// sampling: 0 = random (one extant member of every species, uniformly), 1 = oldest (earliest birth),
//   2 = youngest (latest birth), as samplemethod of pbd_sim().
//
// A simulation is stopped (status "too many lineages" / "too many species") as soon as the number of
// living lineages (good + incipient, both sides together) exceeds max_lineages, the number of lineages
// ever born exceeds 25 * max_lineages (memory), or the number of living species exceeds max_species.

#include <Rcpp.h>
#include <vector>
#include <queue>
#include <utility>
#include <algorithm>
#include <cmath>
#include <ctime>

using namespace Rcpp;

namespace {

struct Lineage {
  int parent;        // parent lineage (0-based), -1 for lineage 1 (the first crown lineage)
  bool parent_inc;   // the parent was incipient at the birth of this lineage
  double birth;      // time of birth (0 = crown, forward time)
  double completion; // time of completion of speciation, -1 if never (good from birth for lineage 1: 0)
  double death;      // time of extinction, -1 if alive at the end
  int label;         // species label (changes at completion)
  int side;          // crown side: 1 or 2
};

struct SideResult {
  int status;        // 0 ok, 1 too many lineages, 2 too many species, 3 time limit
};

class Simulator {
public:
  Simulator(double bg, double la, double bi, double mug, double mui, double age,
            double max_lineages, double max_species, double time_limit)
    : bg_(bg), la_(la), bi_(bi), mug_(mug), mui_(mui), age_(age),
      max_lin_(max_lineages), max_spec_(max_species), time_limit_(time_limit) {
    t_start_ = std::clock();
  }

  // simulate one crown side from scratch, appending its lineages to L_
  // first: index of the first lineage of this side (lineage 1 for side 1, lineage 2 for side 2)
  // returns status; alive lineages of this side are in good_/inc_ (cleared at the start)
  int simulate_side(int side, int other_alive_species) {
    good_.clear(); inc_.clear();
    if (side == 1) {
      L_.push_back(Lineage{-1, false, 0.0, 0.0, -1.0, 1, 1});
      good_.push_back((int)L_.size() - 1);
      next_label_ = 2;
      spec_count_.assign(2, 0); spec_count_[1] = 1; nspec_alive_ = 1;
    } else {
      L_.push_back(Lineage{0, false, 0.0, -1.0, -1.0, 1, 2});
      inc_.push_back((int)L_.size() - 1);
      spec_count_[1] += 1; if (spec_count_[1] == 1) nspec_alive_ += 1;
    }
    double t = 0.0;
    long nevents = 0;
    int extra_alive = (side == 2) ? alive_side1_ : 0;   // living lineages of side 1 (side 1 is finished)
    while (true) {
      const double ng = (double)good_.size(), ni = (double)inc_.size();
      const double r1 = bg_ * ng, r2 = mug_ * ng, r3 = la_ * ni, r4 = bi_ * ni, r5 = mui_ * ni;
      const double rtot = r1 + r2 + r3 + r4 + r5;
      if (rtot <= 0.0) break;
      t += exp_rand() / rtot;
      if (t >= age_) break;
      double u = unif_rand() * rtot;
      if (u < r1) {                                    // good species initiates an incipient species
        int p = good_[pick(good_.size())];
        L_.push_back(Lineage{p, false, t, -1.0, -1.0, L_[p].label, side});
        inc_.push_back((int)L_.size() - 1);
        add_member(L_[p].label);
      } else if (u < r1 + r2) {                        // good species goes extinct
        size_t k = pick(good_.size()); int p = good_[k];
        L_[p].death = t; remove_at(good_, k); remove_member(L_[p].label);
      } else if (u < r1 + r2 + r3) {                   // incipient species completes speciation
        size_t k = pick(inc_.size()); int p = inc_[k];
        remove_member(L_[p].label);
        L_[p].completion = t; L_[p].label = next_label_++;
        spec_count_.push_back(0); add_member(L_[p].label);
        remove_at(inc_, k); good_.push_back(p);
      } else if (u < r1 + r2 + r3 + r4) {              // incipient species initiates an incipient species
        int p = inc_[pick(inc_.size())];
        L_.push_back(Lineage{p, true, t, -1.0, -1.0, L_[p].label, side});
        inc_.push_back((int)L_.size() - 1);
        add_member(L_[p].label);
      } else {                                         // incipient species goes extinct
        size_t k = pick(inc_.size()); int p = inc_[k];
        L_[p].death = t; remove_at(inc_, k); remove_member(L_[p].label);
      }
      if ((double)(good_.size() + inc_.size() + extra_alive) > max_lin_) return 1;
      if ((double)L_.size() > 25.0 * max_lin_) return 1;         // memory: lineages ever born (alive or dead), 48 bytes each
      if ((double)(nspec_alive_ + other_alive_species) > max_spec_) return 2;
      if (++nevents % 10000 == 0 && time_limit_ > 0 &&
          (double)(std::clock() - t_start_) / CLOCKS_PER_SEC > time_limit_) return 3;
    }
    return 0;
  }

  // one attempt at the whole crown; returns status (0 ok, 1-3 stopped, 4 conditioning failed)
  // cond 0: sampled crown; cond 1: pbd_sim conditioning (side by side)
  int attempt(int cond, int sampling, long maxtries, long &tries) {
    while (tries < maxtries) {
      // side 1: must have living lineages
      L_.clear(); spec_count_.clear(); nspec_alive_ = 0; alive_side1_ = 0;
      int st = simulate_side(1, 0);
      tries++;
      if (st != 0) return st;
      if (good_.empty() && inc_.empty()) continue;
      alive_side1_ = (int)(good_.size() + inc_.size());
      size_t n1 = L_.size(); int label1 = next_label_;
      std::vector<int> spec_count1 = spec_count_; int nspec1 = nspec_alive_;
      // side 2: repeat until it has living lineages (cond 0) or a species of its own (cond 1)
      bool ok2 = false;
      while (tries < maxtries) {
        L_.resize(n1); next_label_ = label1; spec_count_ = spec_count1; nspec_alive_ = nspec1;
        st = simulate_side(2, 0);
        if (st != 0) return st;
        if (good_.empty() && inc_.empty()) { tries++; continue; }
        if (cond == 1 && !side2_has_own_species(n1)) { tries++; continue; }
        ok2 = true; break;
      }
      if (!ok2) break;
      sample_representatives(sampling);
      if (cond == 1) return 0;
      // cond 0: both sides must have a representative; otherwise both sides again
      bool s1 = false, s2 = false;
      for (int i : reps_) { if (L_[i].side == 1) s1 = true; else s2 = true; }
      if (s1 && s2) return 0;
      tries++;
    }
    return 4;
  }

  bool side2_has_own_species(size_t n1) {
    // pbd_sim's checkgood(): an extant lineage of side 2 that belongs to a species that arose on side 2,
    // i.e. whose label is not 1 (the labels made on side 2 are new)
    for (size_t i = n1; i < L_.size(); ++i) if (L_[i].death < 0 && L_[i].label != 1) return true;
    return false;
  }

  void sample_representatives(int sampling) {
    // one extant member of every living species
    reps_.clear();
    std::vector<int> chosen(next_label_ + 1, -1), seen(next_label_ + 1, 0);
    for (size_t i = 0; i < L_.size(); ++i) {
      if (L_[i].death >= 0) continue;
      int s = L_[i].label;
      seen[s]++;
      if (chosen[s] < 0) { chosen[s] = (int)i; continue; }
      if (sampling == 0) {                             // reservoir sampling: uniform among the members
        if (unif_rand() * seen[s] < 1.0) chosen[s] = (int)i;
      } else if (sampling == 1) {                      // oldest: earliest birth (lineage 1 is oldest of all)
        if (birth_key(i) < birth_key(chosen[s])) chosen[s] = (int)i;
      } else {                                         // youngest: latest birth
        if (birth_key(i) > birth_key(chosen[s])) chosen[s] = (int)i;
      }
    }
    for (size_t s = 0; s < chosen.size(); ++s) if (chosen[s] >= 0) reps_.push_back(chosen[s]);
  }

  // birth time used for ordering: lineage 1 is born just before lineage 2 (pbd_sim: -1e-10)
  double birth_key(int i) const { return (i == 0) ? -1e-10 : L_[i].birth; }

  // the tree of the representatives: edge matrix (1-based, ape conventions), edge lengths, root time
  // Algorithm: every representative is an entry (current lineage, current birth time, subtree root).
  // Repeatedly take the entry with the latest birth time. If its current lineage's parent is the current
  // lineage of another entry, the two subtrees join in a node at that birth time; otherwise the entry
  // continues as its parent (the branch is extended to the parent's birth time).
  List build_tree() {
    const int n = (int)reps_.size();
    std::vector<double> ntime(n, age_);              // node times; tips at the present
    std::vector<int> c1(n, -1), c2(n, -1);           // children of internal nodes (index >= n)
    std::vector<int> ent_lin(n), ent_node(n);
    parent_of_.assign(n, -1);                         // parent node of every node
    std::vector<int> owner(L_.size(), -1);            // lineage -> entry
    typedef std::pair<double, int> HE;
    std::priority_queue<HE> heap;                    // max-heap on birth time
    for (int k = 0; k < n; ++k) {
      ent_lin[k] = reps_[k]; ent_node[k] = k; owner[reps_[k]] = k;
      heap.push(HE(birth_key(reps_[k]), k));
    }
    int remaining = n;
    while (remaining > 1 && !heap.empty()) {
      HE top = heap.top(); heap.pop();
      int k = top.second; int lin = ent_lin[k];
      int par = L_[lin].parent;
      if (par < 0) continue;                         // lineage 1: nothing above it (only happens when it is alone)
      int kp = owner[par];
      if (kp >= 0) {                                 // join with the entry of the parent at the birth of lin
        ntime.push_back(L_[lin].birth); c1.push_back(ent_node[kp]); c2.push_back(ent_node[k]);
        const int v = (int)ntime.size() - 1;
        parent_of_.push_back(-1); parent_of_[ent_node[kp]] = v; parent_of_[ent_node[k]] = v;
        ent_node[kp] = v;
        owner[lin] = -1; remaining--;
      } else {                                       // continue as the parent
        owner[lin] = -1; owner[par] = k; ent_lin[k] = par;
        heap.push(HE(birth_key(par), k));
      }
    }
    // the entry that is left
    int root = -1;
    for (int k = 0; k < n && root < 0; ++k) if (owner[ent_lin[k]] == k) root = ent_node[k];
    const int nnode = (int)ntime.size() - n;
    // number the nodes in preorder (root = n + 1) and write the edges in that order (cladewise)
    IntegerMatrix edge(std::max(0, 2 * nnode), 2);
    NumericVector el(std::max(0, 2 * nnode));
    IntegerVector tipnum(n);
    if (n == 1) {
      return List::create(_["edge"] = edge, _["edge.length"] = el, _["Nnode"] = 0, _["n_tips"] = 1,
                          _["root_time"] = 0.0, _["tip_lineage"] = IntegerVector::create(reps_[0] + 1));
    }
    // iterative preorder traversal: a node gets its number, and its edge is written, when it is visited;
    // the first child is visited before the second (stack: push the second child first)
    std::vector<int> tip_order(n);
    int next_internal = n + 1, next_tip = 1, ne = 0;
    std::vector<std::pair<int, int> > stack;          // (node, number of its parent)
    stack.push_back(std::make_pair(root, 0));
    while (!stack.empty()) {
      int v = stack.back().first, pn = stack.back().second; stack.pop_back();
      int num;
      if (v < n) { num = next_tip++; tip_order[num - 1] = v; } else num = next_internal++;
      if (pn > 0) {
        edge(ne, 0) = pn; edge(ne, 1) = num;
        int parent_node = (int)parent_of_[v];
        el[ne] = ntime[v] - ntime[parent_node]; ne++;
      }
      if (v >= n) { stack.push_back(std::make_pair(c2[v], num)); stack.push_back(std::make_pair(c1[v], num)); }
    }
    IntegerVector tiplin(n);
    for (int i = 0; i < n; ++i) tiplin[i] = reps_[tip_order[i]] + 1;
    return List::create(_["edge"] = edge, _["edge.length"] = el, _["Nnode"] = nnode, _["n_tips"] = n,
                        _["root_time"] = ntime[root], _["tip_lineage"] = tiplin);
  }

  NumericMatrix L_table() const {
    // pbd_sim-like table: id, parent (negative if incipient at birth), birth, completion, death, label, side
    NumericMatrix M(L_.size(), 7);
    for (size_t i = 0; i < L_.size(); ++i) {
      M(i, 0) = (double)i + 1;
      M(i, 1) = (L_[i].parent < 0) ? 0.0 : (L_[i].parent_inc ? -1.0 : 1.0) * (L_[i].parent + 1);
      M(i, 2) = birth_key((int)i); M(i, 3) = L_[i].completion; M(i, 4) = L_[i].death;
      M(i, 5) = L_[i].label; M(i, 6) = L_[i].side;
    }
    return M;
  }

  int n_good() const { return (int)count_alive(false); }
  int n_inc() const { return (int)count_alive(true); }
  int nspec_alive() const { return nspec_alive_; }
  const std::vector<int>& reps() const { return reps_; }

private:
  size_t pick(size_t n) { size_t k = (size_t)(unif_rand() * (double)n); return (k >= n) ? n - 1 : k; }
  static void remove_at(std::vector<int> &v, size_t k) { v[k] = v.back(); v.pop_back(); }
  void add_member(int s) { if (spec_count_[s]++ == 0) nspec_alive_++; }
  void remove_member(int s) { if (--spec_count_[s] == 0) nspec_alive_--; }
  size_t count_alive(bool incipient) const {
    size_t c = 0;
    for (const Lineage &l : L_) if (l.death < 0 && ((l.completion < 0) == incipient)) c++;
    return c;
  }

  double bg_, la_, bi_, mug_, mui_, age_, max_lin_, max_spec_, time_limit_;
  std::clock_t t_start_;
  std::vector<Lineage> L_;
  std::vector<int> good_, inc_, spec_count_, reps_, parent_of_;
  int next_label_ = 2, nspec_alive_ = 0, alive_side1_ = 0;
};

} // namespace

// [[Rcpp::export]]
List pbd_sim_fast_cpp(NumericVector pars, double age, int cond, int sampling,
                      double max_lineages, double max_species, double maxtries,
                      double time_limit, bool return_L) {
  RNGScope scope;
  if (pars.size() != 5) stop("pars must have 5 elements: b_g, la, b_i, mu_g, mu_i");
  for (int i = 0; i < 5; ++i) if (!(pars[i] >= 0) || !std::isfinite(pars[i])) stop("the rates must be finite and >= 0");
  Simulator sim(pars[0], pars[1], pars[2], pars[3], pars[4], age, max_lineages, max_species, time_limit);
  long tries = 0;
  int st = sim.attempt(cond, sampling, (long)maxtries, tries);
  const char* names[] = {"ok", "too many lineages", "too many species", "time limit", "no surviving clade"};
  List out = List::create(_["status"] = names[st], _["tries"] = (double)tries);
  if (st == 0) {
    out["tree"] = sim.build_tree();
    out["n_good"] = sim.n_good(); out["n_incipient"] = sim.n_inc();
    out["n_species"] = (int)sim.reps().size();
  }
  if (return_L) out["L"] = sim.L_table();
  return out;
}
