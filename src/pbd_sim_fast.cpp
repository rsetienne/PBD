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
// la = Inf: no protractedness. An incipient species completes speciation at its initiation, so there
//   are never incipient species: a good species gives rise to a new good species at rate b_g and goes
//   extinct at rate mu_g (the constant-rate birth-death process; b_i and mu_i play no role). The second
//   crown lineage is then a species of its own from the start.
// Crown: as pbd_sim(), lineage 1 is a good species (label 1) and lineage 2 is an incipient daughter
// of lineage 1 (label 1), both born at time 0. The two crown lineages (sides) evolve independently;
// side 1 is simulated first. Only species 1 can have members on both sides.
//
// cond = 0 ("sampled", for the training trees): side 1 and side 2 must both have extant lineages and
//   each side must have at least one sampled representative, so that the root of the sampled tree is
//   the crown (time 0). Side 2 is simulated again until it has extant lineages; both sides are
//   simulated again if the representatives fail the condition.
// cond = 1 ("pbd_sim"): the conditioning of pbd_sim(): side 1 has extant lineages, side 2 has an
//   extant lineage of a species that arose on side 2 (checkgood()); each side is repeated on its own.
//   The sampled tree can then lose its crown (its root is younger than age); the tree is returned anyway.
//   Used to compare this simulator with pbd_sim().
//
// sampling: 0 = random (one extant member of every species, uniformly), 1 = oldest (earliest birth),
//   2 = youngest (latest birth), as samplemethod of pbd_sim().
//
// Memory. Only the lineages that are alive, or that are ancestors of living lineages, are stored: a
// lineage that dies without living descendants is removed, and a dead lineage with a single stored
// child is spliced out (the child then joins the dead lineage's parent at the dead lineage's birth
// time, which leaves the tree of every set of living lineages unchanged). So every stored dead lineage
// has at least two stored children, and memory grows with the number of living lineages only.
// With full = TRUE nothing is removed: all lineages are kept (the table L and the full tree of all
// lineages, extinct ones included, can then be returned); the simulation stops with an error when more
// than max_full lineages are born.
//
// Limits (statuses):
//   "too many species": the sampled tree would have more than max_species tips. To save time, a side
//     is not simulated further once it has more than species_stop species alive (a "big" side; by
//     default species_stop = 2 * max_species), or once it has at least 10,000 incipient lineages that
//     are expected (a lower bound) to found at least 3 * max_species new species that survive to the
//     present (expected_new_species()); such a side is taken to end with more than max_species
//     species, among them species other than species 1. Whether the attempt would have been simulated
//     again (cond 0: the other side has no representative) is decided exactly: the members of species 1
//     on the big side at the end are drawn from the exact distribution (sampling random: the linear
//     birth-death distribution of Kendall (1948) for the incipient members, which give birth at rate b_i
//     and leave species 1 at rate mu_i + la, plus the daughters of lineage 1 while it lives; sampling
//     oldest/youngest: a simulation of the members of species 1 only), the representative of species 1
//     is drawn, and only if the attempt would be accepted is the draw ended with this status.
//   Early rejection (cond 0, random sampling): when side 1 has only members of species 1 and side 2 has many members
//     of species 1, the attempt is very likely to be repeated (the representative of species 1 must be on side 1); it is
//     then repeated at once with the right probability, in two stages (see early_q()), without changing the
//     distribution of the accepted trees.
//   "too many lineages": more than max_lineages lineages are alive (both sides together): an emergency
//     brake for explosions that cannot be simulated (memory, time).
//   "time limit": more than time_limit seconds of CPU time.
//   "no surviving clade": maxtries simulations of a crown side did not give an accepted tree.
//
// Random numbers. Removing and splicing lineages does not use random numbers, and the lineages are
// visited in the order of their birth when the representatives are drawn; so for a given seed, a
// simulation that ends with status "ok" without an early stop or early rejection (always so without
// limits, for fewer than 10,000 members of species 1 on side 2) gives exactly the tree of the earlier
// version of this simulator (PBD 1.7), which kept all lineages.

#include <Rcpp.h>
#include <vector>
#include <queue>
#include <utility>
#include <algorithm>
#include <cmath>
#include <ctime>
#include <cstdint>
#include <memory>

using namespace Rcpp;

namespace {

enum Status { ST_OK = 0, ST_LINEAGES = 1, ST_SPECIES = 2, ST_TIME = 3, ST_NOCLADE = 4 };
enum SideStatus { SIDE_DONE = 0, SIDE_BRAKE = 1, SIDE_BIG = 2, SIDE_TIME = 3, SIDE_REJECT = 4 };
enum Decision { DEC_ACCEPT = 0, DEC_RETRY = 1, DEC_BRAKE = 2, DEC_TIME = 3 };

const double KEY1 = -1e-10;   // birth time used for lineage 1 (born just before lineage 2, as in pbd_sim)
const double PRED_N0 = 1e4;   // a side with at least this many incipient lineages can be declared big by the
const double PRED_FACTOR = 3; //   expected number of new species: at least PRED_FACTOR * max_species (see expected_new_species)
const double EARLY_N0 = 1e4;  // early rejection (see early_q): at least this many members of species 1 on side 2,
const double EARLY_SURV = 1e3; //   at least this many of them expected to leave descendants in species 1 at the present
                               //   (both can be changed for tests: argument early_n0 of pbd_sim_fast_cpp)

struct Node {
  double birth;            // birth time (forward from the crown); lineage 1: KEY1
  double jt;               // join time: the time at which this node's branch joins its stored parent
  int64_t id;              // number of the lineage in the order of birth (0-based; side 2 after side 1)
  int parent;              // stored parent node (-1 for lineage 1)
  int xorc;                // XOR of the indices of the stored children
  int nrel;                // number of stored children
  int label;               // species label (changes at completion)
  unsigned char alive, incipient, side, parent_inc;
};

// the stored lineages: chunks of 65,536 nodes, so that growing never copies (and never needs twice the memory)
class NodePool {
public:
  Node &operator[](size_t i) { return chunks_[i >> SHIFT][i & MASK]; }
  const Node &operator[](size_t i) const { return chunks_[i >> SHIFT][i & MASK]; }
  size_t size() const { return n_; }
  void push_back(const Node &x) {
    if ((n_ >> SHIFT) >= chunks_.size()) chunks_.emplace_back(new Node[CHUNK]);
    (*this)[n_] = x; n_++;
  }
  void resize_down(size_t n) {                       // drop the nodes from n on (keeps one spare chunk)
    if (n < n_) n_ = n;
    const size_t need = (n_ >> SHIFT) + 2;
    while (chunks_.size() > need) chunks_.pop_back();
  }
  void clear() { resize_down(0); }
private:
  static const size_t SHIFT = 16, CHUNK = (size_t)1 << SHIFT, MASK = CHUNK - 1;
  std::vector<std::unique_ptr<Node[]> > chunks_;
  size_t n_ = 0;
};

class Simulator {
public:
  Simulator(double bg, double la, double bi, double mug, double mui, double age,
            double max_lineages, double max_species, double species_stop, double time_limit,
            bool full, double max_full)
    : bg_(bg), la_(la), bi_(bi), mug_(mug), mui_(mui), age_(age),
      max_lin_(max_lineages), max_spec_(max_species), spec_stop_(species_stop), time_limit_(time_limit),
      full_(full), max_full_(max_full) {
    t_start_ = std::clock();
    la_inf_ = std::isinf(la);
  }

  // ---- one attempt at the whole crown, repeated as the conditioning requires -----------------------
  int attempt(int cond, int sampling, long maxtries, long &tries) {
    cond_ = cond; sampling_ = sampling;
    while (tries < maxtries) {
      reset_all();
      int st = simulate_side(1);
      tries++;
      if (st == SIDE_BRAKE) return ST_LINEAGES;
      if (st == SIDE_TIME) return ST_TIME;
      const bool big1 = (st == SIDE_BIG);
      if (!big1 && side_extinct(1)) continue;
      if (big1 && cond == 1) return ST_SPECIES;   // side 1 is accepted as it is; the tree is too large
      id2_ = next_id_; label2_ = next_label_;
      side1_only_species1_ = !big1 && own_[1] == 0;
      bool ok2 = false, big2 = false, rejected = false;
      while (tries < maxtries) {
        reset_side2();
        st = simulate_side(2);
        if (st == SIDE_BRAKE) return ST_LINEAGES;
        if (st == SIDE_TIME) return ST_TIME;
        if (st == SIDE_REJECT) { rejected = true; break; }
        big2 = (st == SIDE_BIG);
        if (!big2 && side_extinct(2)) { tries++; continue; }
        if (cond == 1 && !big2 && own_[2] == 0) { tries++; continue; }
        ok2 = true; break;
      }
      if (rejected) { early_rejects_++; tries++; continue; }
      if (!ok2) break;
      if (cond == 1) {
        if (big2) return ST_SPECIES;
        sample_representatives(sampling);
        return ((double)reps_.size() > max_spec_) ? ST_SPECIES : ST_OK;
      }
      if (big1 || big2) {
        int d = decide_big(sampling, big1, big2);
        if (d == DEC_ACCEPT) return ST_SPECIES;
        if (d == DEC_BRAKE) return ST_LINEAGES;
        if (d == DEC_TIME) return ST_TIME;
        big_retries_++; tries++; continue;
      }
      sample_representatives(sampling);
      if (early_q_ < 1.0) {
        // side 2 passed the first stage of the early rejection (early_q): side 1 has only members of species 1, so the
        // attempt is accepted only if side 2 has a species of its own and the representative of species 1 is on side 1;
        // the latter is drawn with its probability divided by the probability of the first stage
        if (own_[2] == 0) { tries++; continue; }
        double pa = ((double)n1_[1] / ((double)n1_[1] + (double)n1_[2])) / early_q_;
        if (pa > 1.0) { early_violations_++; pa = 1.0; }
        if (unif_rand() < pa) {
          rep1_on_side1();
          return ((double)reps_.size() > max_spec_) ? ST_SPECIES : ST_OK;
        }
        tries++; continue;
      }
      bool s1 = false, s2 = false;
      for (int i : reps_) { if (nodes_[i].side == 1) s1 = true; else s2 = true; }
      if (s1 && s2) return ((double)reps_.size() > max_spec_) ? ST_SPECIES : ST_OK;
      tries++;
    }
    return ST_NOCLADE;
  }

  // ---- output ----------------------------------------------------------------------------------------
  // the tree of the representatives: edge matrix (1-based, ape conventions), edge lengths, root time.
  // Every representative is an entry (current node, subtree root). Repeatedly take the entry whose current
  // node has the latest join time. If the node's parent is the current node of another entry, the two
  // subtrees join in a node at that time; otherwise the entry continues at the parent.
  List build_tree() {
    const int n = (int)reps_.size();
    std::vector<double> ntime(n, age_);
    std::vector<int> c1(n, -1), c2(n, -1), parent_of(n, -1);
    std::vector<int> ent_lin(n), ent_node(n);
    std::vector<int> owner(nodes_.size(), -1);
    typedef std::pair<double, int> HE;
    std::priority_queue<HE> heap;
    for (int k = 0; k < n; ++k) {
      ent_lin[k] = reps_[k]; ent_node[k] = k; owner[reps_[k]] = k;
      heap.push(HE(nodes_[reps_[k]].jt, k));
    }
    int remaining = n;
    while (remaining > 1 && !heap.empty()) {
      HE top = heap.top(); heap.pop();
      int k = top.second; int lin = ent_lin[k];
      int par = nodes_[lin].parent;
      if (par < 0) continue;
      int kp = owner[par];
      if (kp >= 0) {
        ntime.push_back(nodes_[lin].jt); c1.push_back(ent_node[kp]); c2.push_back(ent_node[k]);
        const int v = (int)ntime.size() - 1;
        parent_of.push_back(-1); parent_of[ent_node[kp]] = v; parent_of[ent_node[k]] = v;
        ent_node[kp] = v;
        owner[lin] = -1; remaining--;
      } else {
        owner[lin] = -1; owner[par] = k; ent_lin[k] = par;
        heap.push(HE(nodes_[par].jt, k));
      }
    }
    int root = -1;
    for (int k = 0; k < n && root < 0; ++k) if (owner[ent_lin[k]] == k) root = ent_node[k];
    std::vector<int> node_lin;   // not needed for the sampled tree
    List tr = write_tree(n, root, ntime, c1, c2, parent_of, node_lin);
    IntegerVector tipnum = tr["tip_order"];
    IntegerVector tiplin(n);
    for (int i = 0; i < n; ++i) tiplin[i] = (int)nodes_[reps_[tipnum[i]]].id + 1;
    tr["tip_lineage"] = tiplin;
    return tr;
  }

  // the tree of all lineages (full mode): every lineage is a tip (at its extinction time, or at the
  // present); a daughter joins its parent's lineage at its birth time.
  List build_full_tree() {
    const int n = (int)nodes_.size();
    std::vector<double> ntime(n);
    for (int i = 0; i < n; ++i) ntime[i] = (death_[i] >= 0) ? death_[i] : age_;
    std::vector<int> c1(n, -1), c2(n, -1), parent_of(n, -1), cur(n);
    std::vector<int> node_lin(n);
    for (int i = 0; i < n; ++i) { cur[i] = i; node_lin[i] = i; }
    std::vector<int> order(n);
    for (int i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [this](int a, int b) { return nodes_[a].birth > nodes_[b].birth; });
    for (int x : order) {
      int p = nodes_[x].parent;
      if (p < 0) continue;
      ntime.push_back(nodes_[x].birth); c1.push_back(cur[p]); c2.push_back(cur[x]);
      const int v = (int)ntime.size() - 1;
      parent_of.push_back(-1); parent_of[cur[p]] = v; parent_of[cur[x]] = v;
      node_lin.push_back(p);
      cur[p] = v;
    }
    List tr = write_tree(n, cur[0], ntime, c1, c2, parent_of, node_lin);
    return tr;
  }

  NumericMatrix L_table() const {
    // pbd_sim-like table: id, parent (negative if incipient at birth), birth, completion, death, label, side
    NumericMatrix M(nodes_.size(), 7);
    for (size_t i = 0; i < nodes_.size(); ++i) {
      const Node &x = nodes_[i];
      M(i, 0) = (double)x.id + 1;
      M(i, 1) = (x.parent < 0) ? 0.0 : (x.parent_inc ? -1.0 : 1.0) * ((double)nodes_[x.parent].id + 1);
      M(i, 2) = x.birth; M(i, 3) = completion_[i]; M(i, 4) = death_[i];
      M(i, 5) = x.label; M(i, 6) = x.side;
    }
    return M;
  }

  int n_good() const { return (int)(good_[1].size() + good_[2].size()); }
  int n_inc() const { return (int)(inc_[1].size() + inc_[2].size()); }
  int n_stored() const { return (int)(nodes_.size() - free_.size()); }
  int n_tips() const { return (int)reps_.size(); }
  double big_retries() const { return big_retries_; }
  void set_audit(bool a) { audit_ = a; }
  void set_early(bool e, double n0, double surv) { early_ = e; early_n0_ = n0; early_surv_ = surv; }
  double early_rejects() const { return early_rejects_; }
  double early_violations() const { return early_violations_; }
  NumericVector audit_records() const { return NumericVector(audit_rec_.begin(), audit_rec_.end()); }

private:
  // ---- the simulation of one side ---------------------------------------------------------------------
  int simulate_side(int s) {
    if (s == 1) {
      int i = alloc();
      nodes_[i] = Node{KEY1, KEY1, next_id_++, -1, 0, 0, 1, 1, 0, 1, 0};
      if (full_) completion_[i] = 0.0;
      good_[1].push_back(i); add_member(1, 1);
    } else {
      int i = alloc();
      nodes_[i] = Node{0.0, 0.0, next_id_++, 0, 0, 0, 1, 1, 1, 2, 0};
      nodes_[0].nrel++; nodes_[0].xorc ^= i;
      inc_[2].push_back(i); add_member(1, 2);
      if (la_inf_) { complete(i, 0.0); inc_[2].pop_back(); good_[2].push_back(i); }   // a new species at once
    }
    std::vector<int> &good = good_[s], &inc = inc_[s];
    double t = 0.0, tflag = -1.0;
    long nevents = 0;
    int flag = 0;
    while (true) {
      const double ng = (double)good.size(), ni = (double)inc.size();
      const double r1 = bg_ * ng, r2 = mug_ * ng, r3 = (ni > 0.0) ? la_ * ni : 0.0, r4 = bi_ * ni, r5 = mui_ * ni;
      const double rtot = r1 + r2 + r3 + r4 + r5;
      if (rtot <= 0.0) break;
      t += exp_rand() / rtot;
      if (t >= age_) break;
      double u = unif_rand() * rtot;
      if (u < r1) {                                    // good species initiates an incipient species
        int p = good[pick(good.size())];
        give_birth(p, t, s, false);
      } else if (u < r1 + r2) {                        // good species goes extinct
        size_t k = pick(good.size()); int p = good[k];
        remove_at(good, k); die(p, t);
      } else if (u < r1 + r2 + r3) {                   // incipient species completes speciation
        size_t k = pick(inc.size()); int p = inc[k];
        complete(p, t);
        remove_at(inc, k); good.push_back(p);
      } else if (u < r1 + r2 + r3 + r4) {              // incipient species initiates an incipient species
        int p = inc[pick(inc.size())];
        give_birth(p, t, s, true);
      } else {                                         // incipient species goes extinct
        size_t k = pick(inc.size()); int p = inc[k];
        remove_at(inc, k); die(p, t);
      }
      if (n_alive() > max_lin_) return SIDE_BRAKE;
      if (full_ && (double)nodes_.size() > max_full_) {
        stop("pbd_sim_fast(): more than max_full = %.0f lineages were born, too many to keep them all (full = TRUE or return_L = TRUE). "
             "Increase max_full (about 200 bytes of memory per lineage), or use full = FALSE and return_L = FALSE.", max_full_);
      }
      if (side_species(s) > spec_stop_) {
        if (!audit_) { tbig_[s] = t; return SIDE_BIG; }
        if (flag == 0) { flag = 1; tflag = t; }
      }
      if ((++nevents & 1023) == 0) {
        if (over_time()) return SIDE_TIME;
        if ((double)inc.size() >= PRED_N0 && expected_new_species(inc.size(), age_ - t) >= PRED_FACTOR * max_spec_) {
          if (!audit_) { tbig_[s] = t; return SIDE_BIG; }
          if (flag == 0) { flag = 2; tflag = t; }
        }
        if (s == 2 && early_ && early_q_ >= 1.0 && cond_ == 0 && sampling_ == 0 && side1_only_species1_ &&
            (double)n1_[2] >= early_n0_) {
          const double q = early_q(age_ - t);
          if (q < 1.0) {
            if (unif_rand() >= q) return SIDE_REJECT;
            early_q_ = q;
          }
        }
      }
    }
    if (audit_ && flag > 0) {                          // audit: a side that would have been stopped, simulated to the end
      audit_rec_.push_back((double)s); audit_rec_.push_back((double)flag); audit_rec_.push_back(tflag);
      audit_rec_.push_back(side_species(s)); audit_rec_.push_back((double)own_[s]);
    }
    return SIDE_DONE;
  }

  // Early rejection (cond 0, random sampling). When side 1 has only members of species 1, an attempt is accepted only if
  // the representative of species 1 is on side 1, which happens with probability n1 / (n1 + N2), where n1 and N2 are the
  // members of species 1 on side 1 and, at the present, on side 2. When side 2 has m0 >= EARLY_N0 members of species 1
  // (all incipient) at time T - s, N2 is the sum of m0 independent linear birth-death processes (birth b_i, death
  // mu_i + la; Kendall 1948) with mean exp((b_i - mu_i - la) s) each; with at least EARLY_SURV of them expected to
  // survive, N2 is practically certain to exceed L = m0 exp((b_i - mu_i - la) s) / 2. Then q = n1 / (n1 + L) bounds the
  // acceptance probability: the attempt goes on with probability q (otherwise it is repeated at once), and at the end
  // the representative of species 1 is put on side 1 with probability n1 / (n1 + N2) / q. The product is the exact
  // probability; a bound that fails (never seen) is counted in early_violations.
  double early_q(double s) const {
    const double lam = bi_, mu = mui_ + la_, r = lam - mu, m0 = (double)n1_[2];
    double pa;                                         // probability that one lineage leaves descendants at the present
    if (std::fabs(r) * s < 1e-9) pa = 1.0 / (1.0 + lam * s);
    else { const double E = std::expm1(r * s); pa = r * (1.0 + E) / (r + lam * E); }
    if (!(m0 * pa >= early_surv_)) return 1.0;
    const double L = 0.5 * m0 * std::exp(r * s);
    const double n1 = (double)n1_[1];
    return n1 / (n1 + L);
  }

  // the representative of species 1: a uniformly chosen member on side 1 (after the early rejection)
  void rep1_on_side1() {
    std::vector<int> m;
    for (int i : good_[1]) if (nodes_[i].label == 1) m.push_back(i);
    for (int i : inc_[1]) if (nodes_[i].label == 1) m.push_back(i);
    const int pick1 = m[pick(m.size())];
    for (int &r : reps_) if (nodes_[r].label == 1) r = pick1;
  }

  // a lower bound of the expected number of species that ni incipient lineages found in the remaining time s
  // and whose founder is still alive at the present: each completion (rate la) founds a new species, the
  // incipient lineages number at least ni * exp((b_i - mu_i - la) u) in expectation (good lineages, which
  // add to them, are ignored), and the founder survives to the present with probability exp(-mu_g (s - u)).
  // With at least PRED_N0 incipient lineages (independent contributions), the number of such species is close to
  // its expectation, so a side for which this bound exceeds PRED_FACTOR * max_species ends with more than
  // max_species species: the side is big.
  double expected_new_species(double ni, double s) const {
    const double r = bi_ - mui_ - la_ + mug_;
    const double integral = (std::fabs(r) * s < 1e-9) ? s : std::expm1(r * s) / r;
    return la_ * ni * std::exp(-mug_ * s) * integral;
  }

  void give_birth(int p, double t, int s, bool parent_inc) {
    const int lab = nodes_[p].label;
    int c = alloc();                                   // may move nodes_: no references across this call
    nodes_[c] = Node{t, t, next_id_++, p, 0, 0, lab, 1, 1, (unsigned char)s, (unsigned char)parent_inc};
    nodes_[p].nrel++; nodes_[p].xorc ^= c;
    inc_[s].push_back(c); add_member(lab, s);
    if (la_inf_) { complete(c, t); inc_[s].pop_back(); good_[s].push_back(c); }   // la = Inf: a new species at once
  }

  void complete(int p, double t) {
    Node &x = nodes_[p];
    remove_member(x.label, x.side);
    x.label = new_label(); x.incipient = 0;
    add_member(x.label, x.side);
    if (full_) completion_[p] = t;
  }

  void die(int p, double t) {
    Node &x = nodes_[p];
    x.alive = 0;
    remove_member(x.label, x.side);
    if (full_) { death_[p] = t; return; }
    cleanup(p);
  }

  // remove a dead node without stored children and splice out a dead node with one stored child,
  // then continue with the parent (lineage 1, node 0, is never removed)
  void cleanup(int x) {
    while (x > 0) {
      Node &n = nodes_[x];
      if (n.alive || n.nrel >= 2) return;
      const int p = n.parent;
      if (n.nrel == 0) {
        nodes_[p].nrel--; nodes_[p].xorc ^= x;
        free_.push_back(x);
        x = p;
      } else {                                         // one stored child: splice
        const int c = n.xorc;
        nodes_[c].parent = p; nodes_[c].jt = n.jt; nodes_[c].parent_inc = n.parent_inc;
        nodes_[p].xorc ^= x ^ c;
        free_.push_back(x);
        return;
      }
    }
  }

  int alloc() {
    if (!full_ && !free_.empty()) { int i = free_.back(); free_.pop_back(); return i; }
    nodes_.push_back(Node());
    if (full_) { completion_.push_back(-1.0); death_.push_back(-1.0); }
    return (int)nodes_.size() - 1;
  }

  // ---- species bookkeeping -----------------------------------------------------------------------------
  // species 1 can have members on both sides; every other species lives on one side only
  int new_label() {
    if (!full_ && !free_labels_.empty()) { int l = free_labels_.back(); free_labels_.pop_back(); return l; }
    spec_count_.push_back(0);
    return next_label_++;
  }
  void add_member(int lab, int s) {
    if (lab == 1) { n1_[s]++; return; }
    if (spec_count_[lab]++ == 0) own_[s]++;
  }
  void remove_member(int lab, int s) {
    if (lab == 1) { n1_[s]--; return; }
    if (--spec_count_[lab] == 0) { own_[s]--; if (!full_) free_labels_.push_back(lab); }
  }
  double side_species(int s) const { return (double)own_[s] + (n1_[s] > 0 ? 1.0 : 0.0); }
  bool side_extinct(int s) const { return good_[s].empty() && inc_[s].empty(); }
  double n_alive() const { return (double)(good_[1].size() + inc_[1].size() + good_[2].size() + inc_[2].size()); }

  void reset_all() {
    nodes_.clear(); free_.clear(); completion_.clear(); death_.clear();
    for (int s = 0; s < 3; ++s) { good_[s].clear(); inc_[s].clear(); n1_[s] = 0; own_[s] = 0; tbig_[s] = -1.0; }
    spec_count_.assign(2, 0); free_labels_.clear(); next_label_ = 2; next_id_ = 0; early_q_ = 1.0;
  }

  // remove side 2 (to simulate it again): its lineages are killed (and so removed), or, in full mode,
  // the stored lineages of side 2 (all after those of side 1) are dropped
  void reset_side2() {
    std::vector<int> liv(good_[2]); liv.insert(liv.end(), inc_[2].begin(), inc_[2].end());
    good_[2].clear(); inc_[2].clear();
    for (int i : liv) { Node &x = nodes_[i]; x.alive = 0; remove_member(x.label, 2); if (!full_) cleanup(i); }
    if (full_) {
      nodes_.resize_down((size_t)id2_); completion_.resize((size_t)id2_); death_.resize((size_t)id2_);
      spec_count_.resize((size_t)label2_); next_label_ = label2_;
    }
    n1_[2] = 0; own_[2] = 0; tbig_[2] = -1.0; early_q_ = 1.0;
    next_id_ = id2_;
  }

  // ---- representatives -------------------------------------------------------------------------------
  void sample_representatives(int sampling) {
    // one extant member of every living species; the living lineages are visited in the order of birth
    std::vector<int> liv;
    liv.reserve((size_t)n_alive());
    for (int s = 1; s <= 2; ++s) {
      liv.insert(liv.end(), good_[s].begin(), good_[s].end());
      liv.insert(liv.end(), inc_[s].begin(), inc_[s].end());
    }
    std::sort(liv.begin(), liv.end(), [this](int a, int b) { return nodes_[a].id < nodes_[b].id; });
    reps_.clear();
    const size_t nl = spec_count_.size();
    std::vector<int> chosen(nl, -1), seen(nl, 0);
    for (int i : liv) {
      int s = nodes_[i].label;
      seen[s]++;
      if (chosen[s] < 0) { chosen[s] = i; continue; }
      if (sampling == 0) {                             // reservoir sampling: uniform among the members
        if (unif_rand() * seen[s] < 1.0) chosen[s] = i;
      } else if (sampling == 1) {                      // oldest: earliest birth
        if (nodes_[i].birth < nodes_[chosen[s]].birth) chosen[s] = i;
      } else {                                         // youngest: latest birth
        if (nodes_[i].birth > nodes_[chosen[s]].birth) chosen[s] = i;
      }
    }
    for (size_t s = 0; s < nl; ++s) if (chosen[s] >= 0) reps_.push_back(chosen[s]);
  }

  // ---- the decision for an attempt with a big side (cond 0) ------------------------------------------
  // A big side has a representative (a species other than species 1). A side that is not big has one if it
  // has a living lineage of a species other than species 1; otherwise (only members of species 1) it has
  // one only if the representative of species 1 is one of its members. Then the members of species 1 that
  // the big side would have at the end are drawn, and the representative of species 1 is drawn.
  int decide_big(int sampling, bool big1, bool big2) {
    const bool c1 = big1 || own_[1] > 0, c2 = big2 || own_[2] > 0;
    if (c1 && c2) return DEC_ACCEPT;
    const int Y = c1 ? 2 : 1, X = 3 - Y;             // Y: complete, only members of species 1; X: big
    const double sX = age_ - tbig_[X];
    const bool l1 = (X == 1) && nodes_[0].alive;     // lineage 1 (good, species 1) alive on the big side
    const double ninc = (double)n1_[X] - (l1 ? 1.0 : 0.0);
    if (sampling == 0) {
      double nX = kendall(ninc, bi_, mui_ + la_, sX);
      if (l1) {                                        // lineage 1: lives for an exponential time, and its daughters
        const double life = (mug_ > 0) ? exp_rand() / mug_ : R_PosInf;
        const double dur = std::min(life, sX);
        if (life >= sX) nX += 1.0;
        const double m = (bg_ > 0 && dur > 0) ? R::rpois(bg_ * dur) : 0.0;
        for (double j = 0; j < m; j += 1.0) nX += kendall(1.0, bi_, mui_ + la_, sX - unif_rand() * dur);
      }
      const double nY = (double)n1_[Y];
      double pacc = nY / (nY + nX);
      if (early_q_ < 1.0) {                            // after the first stage of the early rejection (then Y = 1)
        pacc /= early_q_;
        if (pacc > 1.0) { early_violations_++; pacc = 1.0; }
      }
      return (unif_rand() < pacc) ? DEC_ACCEPT : DEC_RETRY;
    }
    // oldest / youngest: simulate the members of species 1 on the big side to the end
    std::vector<double> bt;
    for (int i : inc_[X]) if (nodes_[i].label == 1) bt.push_back(nodes_[i].birth);
    bool l1x = l1;
    double t = tbig_[X];
    long nevents = 0;
    while (true) {
      const double nb = (double)bt.size();
      // (la = Inf: the daughters of lineage 1 are new species at once, not members of species 1)
      const double r1 = (l1x && !la_inf_) ? bg_ : 0.0, r2 = l1x ? mug_ : 0.0, r3 = bi_ * nb, r4 = (nb > 0.0) ? (la_ + mui_) * nb : 0.0;
      const double rtot = r1 + r2 + r3 + r4;
      if (rtot <= 0.0) break;
      t += exp_rand() / rtot;
      if (t >= age_) break;
      const double u = unif_rand() * rtot;
      if (u < r1) bt.push_back(t);
      else if (u < r1 + r2) l1x = false;
      else if (u < r1 + r2 + r3) bt.push_back(t);
      else { size_t k = pick(bt.size()); bt[k] = bt.back(); bt.pop_back(); }
      if ((double)bt.size() + n_alive() > max_lin_) return DEC_BRAKE;
      if (++nevents % 10000 == 0 && over_time()) return DEC_TIME;
    }
    const bool foundX = l1x || !bt.empty();
    if (!foundX) return DEC_ACCEPT;
    double keyX;
    if (sampling == 1) keyX = l1x ? KEY1 : *std::min_element(bt.begin(), bt.end());
    else keyX = bt.empty() ? KEY1 : *std::max_element(bt.begin(), bt.end());
    double keyY = (sampling == 1) ? R_PosInf : R_NegInf;
    for (int s = 0; s < 2; ++s) {
      const std::vector<int> &v = (s == 0) ? good_[Y] : inc_[Y];
      for (int i : v) {
        if (nodes_[i].label != 1) continue;
        if (sampling == 1) keyY = std::min(keyY, nodes_[i].birth); else keyY = std::max(keyY, nodes_[i].birth);
      }
    }
    const bool Ywins = (sampling == 1) ? (keyY < keyX) : (keyY > keyX);
    return Ywins ? DEC_ACCEPT : DEC_RETRY;
  }

  // number of lineages after time s of a linear birth-death process (birth rate lam, death rate mu) that
  // starts with n0 lineages (Kendall 1948): each lineage leaves 0 with probability a, and otherwise a
  // geometric number k >= 1 with P(k) = (1 - b) b^(k - 1)
  static double kendall(double n0, double lam, double mu, double s) {
    if (n0 <= 0) return 0.0;
    if (s <= 0) return n0;
    if (std::isinf(mu)) return 0.0;                    // (la = Inf) every lineage leaves at once
    const double r = lam - mu;
    double pa, pb;                                     // 1 - a, 1 - b
    if (std::fabs(r) * s < 1e-9) {
      pa = pb = 1.0 / (1.0 + 0.5 * (lam + mu) * s);
    } else {
      const double E = std::expm1(r * s), den = r + lam * E;
      pa = r * (1.0 + E) / den; pb = r / den;
    }
    pa = std::min(1.0, std::max(0.0, pa)); pb = std::min(1.0, std::max(0.0, pb));
    const double k = R::rbinom(n0, pa);
    if (k <= 0) return 0.0;
    return (pb < 1.0) ? k + R::rnbinom(k, pb) : k;
  }

  // ---- writing a tree ----------------------------------------------------------------------------------
  // n tips (nodes 0..n-1), internal nodes n.. with children c1, c2; preorder numbering (root = n + 1),
  // edges written in that order (cladewise); node_lin (if given): the lineage of every node's edge
  List write_tree(int n, int root, const std::vector<double> &ntime, const std::vector<int> &c1,
                  const std::vector<int> &c2, const std::vector<int> &parent_of, const std::vector<int> &node_lin) {
    const int nnode = (int)ntime.size() - n;
    IntegerMatrix edge(std::max(0, 2 * nnode), 2);
    NumericVector el(std::max(0, 2 * nnode)), etop(std::max(0, 2 * nnode));
    IntegerVector elin(node_lin.empty() ? 0 : std::max(0, 2 * nnode));
    IntegerVector tip_order(n);
    if (n == 1) {
      tip_order[0] = 0;
      return List::create(_["edge"] = edge, _["edge.length"] = el, _["Nnode"] = 0, _["n_tips"] = 1,
                          _["root_time"] = 0.0, _["tip_order"] = tip_order);
    }
    int next_internal = n + 1, next_tip = 1, ne = 0;
    std::vector<std::pair<int, int> > stack;
    stack.push_back(std::make_pair(root, 0));
    while (!stack.empty()) {
      int v = stack.back().first, pn = stack.back().second; stack.pop_back();
      int num;
      if (v < n) { num = next_tip++; tip_order[num - 1] = v; } else num = next_internal++;
      if (pn > 0) {
        edge(ne, 0) = pn; edge(ne, 1) = num;
        const int pv = parent_of[v];
        el[ne] = ntime[v] - ntime[pv]; etop[ne] = ntime[pv];
        if (!node_lin.empty()) elin[ne] = (int)nodes_[node_lin[v]].id + 1;
        ne++;
      }
      if (v >= n) { stack.push_back(std::make_pair(c2[v], num)); stack.push_back(std::make_pair(c1[v], num)); }
    }
    List out = List::create(_["edge"] = edge, _["edge.length"] = el, _["Nnode"] = nnode, _["n_tips"] = n,
                            _["root_time"] = ntime[root], _["tip_order"] = tip_order);
    if (!node_lin.empty()) {
      IntegerVector tiplin(n);
      for (int i = 0; i < n; ++i) tiplin[i] = (int)nodes_[tip_order[i]].id + 1;
      out["tip_lineage"] = tiplin; out["edge_lineage"] = elin; out["edge_start"] = etop;
    }
    return out;
  }

  // ---- helpers -----------------------------------------------------------------------------------------
  size_t pick(size_t n) { size_t k = (size_t)(unif_rand() * (double)n); return (k >= n) ? n - 1 : k; }
  static void remove_at(std::vector<int> &v, size_t k) { v[k] = v.back(); v.pop_back(); }
  bool over_time() const {
    return time_limit_ > 0 && std::isfinite(time_limit_) &&
      (double)(std::clock() - t_start_) / CLOCKS_PER_SEC > time_limit_;
  }

  double bg_, la_, bi_, mug_, mui_, age_, max_lin_, max_spec_, spec_stop_, time_limit_;
  bool full_, la_inf_ = false;
  double max_full_;
  std::clock_t t_start_;
  NodePool nodes_;
  std::vector<int> free_, free_labels_, spec_count_, reps_;
  std::vector<double> completion_, death_;           // full mode only
  std::vector<int> good_[3], inc_[3];                // living lineages per side (index 1, 2)
  int n1_[3] = {0, 0, 0}, own_[3] = {0, 0, 0};       // members of species 1, and other living species, per side
  double tbig_[3] = {-1.0, -1.0, -1.0};
  int next_label_ = 2;
  int64_t next_id_ = 0, id2_ = 0;
  int label2_ = 2;
  double big_retries_ = 0;                           // attempts with a big side that were simulated again
  bool audit_ = false;                               // check of the early stops: sides are simulated to the end
  bool early_ = true;                                // early rejection (early_q)
  int cond_ = 0, sampling_ = 0;
  bool side1_only_species1_ = false;
  double early_q_ = 1.0, early_rejects_ = 0, early_violations_ = 0;
  double early_n0_ = EARLY_N0, early_surv_ = EARLY_SURV;
  std::vector<double> audit_rec_;                    //   (side, rule, time, species at the end, other species at the end)
};

} // namespace

// [[Rcpp::export]]
List pbd_sim_fast_cpp(NumericVector pars, double age, int cond, int sampling,
                      double max_lineages, double max_species, double species_stop, double maxtries,
                      double time_limit, bool full, double max_full, bool return_L, bool full_tree,
                      bool audit = false, bool early_reject = true,
                      NumericVector early_n0 = NumericVector::create(1e4, 1e3)) {
  RNGScope scope;
  if (pars.size() != 5) stop("pars must have 5 elements: b_g, la, b_i, mu_g, mu_i");
  for (int i = 0; i < 5; ++i) if (!(pars[i] >= 0) || (i != 1 && !std::isfinite(pars[i]))) stop("the rates must be >= 0, and finite except la");
  Simulator sim(pars[0], pars[1], pars[2], pars[3], pars[4], age, max_lineages, max_species, species_stop,
                time_limit, full, max_full);
  sim.set_audit(audit); sim.set_early(early_reject, early_n0[0], early_n0[1]);
  long tries = 0;
  int st = sim.attempt(cond, sampling, (long)maxtries, tries);
  const char* names[] = {"ok", "too many lineages", "too many species", "time limit", "no surviving clade"};
  List out = List::create(_["status"] = names[st], _["tries"] = (double)tries);
  if (st == ST_OK) {
    out["tree"] = sim.build_tree();
    out["n_good"] = sim.n_good(); out["n_incipient"] = sim.n_inc();
    out["n_species"] = sim.n_tips();
  }
  out["n_stored"] = sim.n_stored();
  out["big_retries"] = sim.big_retries();
  if (audit) out["audit"] = sim.audit_records();
  out["early_rejects"] = sim.early_rejects();
  out["early_violations"] = sim.early_violations();
  if (full && return_L) out["L"] = sim.L_table();
  if (full && full_tree && st == ST_OK) out["full_tree"] = sim.build_full_tree();
  return out;
}
