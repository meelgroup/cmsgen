#include "cmsgen.h"
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <set>
#include <vector>

using namespace CMSGen;
using std::vector;

#define CHECK(x) do { if (!(x)) { \
    std::cerr << __FILE__ << ":" << __LINE__ << " failed: " << #x << std::endl; exit(1); } } while (0)

static const int N = 4000;

static double share(SATSolver& s, const uint32_t var)
{
    int num = 0;
    for (int i = 0; i < N; i++) {
        CHECK(s.solve() == l_True);
        num += s.get_model()[var] == l_True;
    }
    return (double)num/N;
}

// 6 standard deviations
static bool near(const double got, const double weight)
{
    return std::abs(got-weight) <= 6*std::sqrt(weight*(1-weight)/N);
}

static void free_variables_follow_their_weight()
{
    for (const double w: {0.0, 0.005, 0.05, 0.1, 0.5, 0.75, 0.99, 1.0}) {
        SATSolver s;
        s.new_vars(3);
        s.set_var_weight(Lit(1, false), w);
        CHECK(near(share(s, 1), w));
        CHECK(near(share(s, 0), 0.5));
        CHECK(near(share(s, 2), 0.5));
    }
}

static void weight_can_change_between_solves()
{
    SATSolver s;
    s.new_vars(2);
    s.set_var_weight(Lit(0, false), 0.1);
    CHECK(near(share(s, 0), 0.1));
    s.set_var_weight(Lit(0, false), 0.9);
    CHECK(near(share(s, 0), 0.9));
}

static void weight_survives_new_variables_and_clauses()
{
    SATSolver s;
    s.new_vars(2);
    s.set_var_weight(Lit(1, false), 0.05);
    s.add_clause({Lit(0, false)});
    s.new_vars(50);
    s.set_var_weight(Lit(40, false), 0.95);
    s.add_clause({Lit(10, false), Lit(11, true)});
    CHECK(near(share(s, 1), 0.05));
    CHECK(near(share(s, 40), 0.95));
    CHECK(share(s, 0) == 1.0);
}

static void clauses_beat_weights()
{
    SATSolver s;
    s.new_vars(2);
    s.set_var_weight(Lit(0, false), 0.0);
    s.set_var_weight(Lit(1, false), 1.0);
    s.add_clause({Lit(0, false)});
    s.add_clause({Lit(1, true)});
    CHECK(share(s, 0) == 1.0);
    CHECK(share(s, 1) == 0.0);
}

static void xors_and_all_solutions()
{
    SATSolver s;
    s.new_vars(4);
    s.add_xor_clause({0, 1, 2}, true);
    s.add_xor_clause({1, 2, 3}, false);
    std::set<vector<bool>> seen;
    for (int i = 0; i < 300; i++) {
        CHECK(s.solve() == l_True);
        vector<bool> m;
        for (const lbool v: s.get_model()) m.push_back(v == l_True);
        CHECK(m[0]^m[1]^m[2]);
        CHECK(!(m[1]^m[2]^m[3]));
        seen.insert(m);
    }
    CHECK(seen.size() == 4);
}

static void assumptions()
{
    SATSolver s;
    s.new_vars(2);
    s.set_var_weight(Lit(0, false), 0.0);
    s.add_clause({Lit(0, true), Lit(1, false)});
    const vector<Lit> both = {Lit(0, false), Lit(1, true)};
    CHECK(s.solve(&both) == l_False);
    CHECK(!s.get_conflict().empty());
    CHECK(s.okay());
    const vector<Lit> one = {Lit(0, false)};
    CHECK(s.solve(&one) == l_True);
    CHECK(s.get_model()[0] == l_True && s.get_model()[1] == l_True);
}

static void unsatisfiable()
{
    SATSolver s;
    s.new_var();
    s.add_clause({Lit(0, false)});
    s.add_clause({Lit(0, true)});
    CHECK(s.solve() == l_False);
    CHECK(!s.okay());
}

static void seed_decides_the_samples()
{
    auto run = [](uint32_t seed) {
        SATSolver s(nullptr, nullptr, &seed);
        s.new_vars(30);
        vector<bool> ret;
        for (int i = 0; i < 10; i++) {
            CHECK(s.solve() == l_True);
            for (const lbool v: s.get_model()) ret.push_back(v == l_True);
        }
        return ret;
    };
    CHECK(run(1) == run(1));
    CHECK(run(1) != run(2));
}

static void resample_makes_or_uniform()
{
    SATSolver s;
    s.new_vars(3);
    s.add_clause({Lit(0, false), Lit(1, false)});
    s.set_resample(32);
    CHECK(near(share(s, 0), 2.0/3));
    const vector<Lit> one = {Lit(0, true)};
    CHECK(s.solve(&one) == l_True);
    CHECK(s.get_model()[0] == l_False && s.get_model()[1] == l_True);
    s.add_clause({Lit(0, true)});
    s.add_clause({Lit(1, true)});
    CHECK(s.solve() == l_False);
}

int main()
{
    free_variables_follow_their_weight();
    weight_can_change_between_solves();
    weight_survives_new_variables_and_clauses();
    clauses_beat_weights();
    xors_and_all_solutions();
    assumptions();
    unsatisfiable();
    seed_decides_the_samples();
    resample_makes_or_uniform();
    return 0;
}
