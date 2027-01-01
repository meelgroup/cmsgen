/******************************************
Copyright (c) 2016, Mate Soos

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
***********************************************/

#ifndef SIMPLIFIER_H
#define SIMPLIFIER_H


#include <string>
#include <vector>

#include "clause.h"
#include "solvertypes.h"
#include "watcharray.h"

namespace CMSGen {

using std::vector;

class Solver;
class SubsumeStrengthen;

/**
@brief Occurrence-list based subsumption and self-subsuming resolution
*/
class OccSimplifier
{
public:
    explicit OccSimplifier(Solver* solver);
    ~OccSimplifier();

    bool simplify(const bool _startup);

    struct Stats
    {
        Stats& operator+=(const Stats& other);
        void clear();
        double total_time(OccSimplifier* occs) const;

        uint64_t numCalls = 0;
        double linkInTime = 0;
        double finalCleanupTime = 0;
        uint64_t zeroDepthAssings = 0;
    };
    const Stats& get_stats() const;
    const SubsumeStrengthen* get_sub_str() const;

private:
    friend class SubsumeStrengthen;
    SubsumeStrengthen* sub_str;
    Solver* solver;
    bool startup = false;

    vector<ClOffset> clauses;
    vector<ClOffset> added_long_cl;
    vector<std::pair<Lit, Lit> > added_bin_cl;
    vector<ClOffset> cl_to_free_later;
    vector<Lit> tmp_bin_cl;

    //Time limits
    uint64_t clause_lits_added;
    int64_t  strengthening_time_limit;
    int64_t  subsumption_time_limit;
    int64_t* limit_to_decrease;
    void set_limits();

    //Setup
    bool setup();
    bool fill_occur();
    bool fill_occur_and_print_stats();
    struct LinkInData
    {
        LinkInData()
        {}

        LinkInData(uint64_t _cl_linked, uint64_t _cl_not_linked) :
            cl_linked(_cl_linked)
            , cl_not_linked(_cl_not_linked)
        {}

        LinkInData& combine(const LinkInData& other)
        {
            cl_linked += other.cl_linked;
            cl_not_linked += other.cl_not_linked;
            return *this;
        }

        uint64_t cl_linked = 0;
        uint64_t cl_not_linked = 0;
    };
    LinkInData link_in_data_irred;
    LinkInData link_in_data_red;
    uint64_t calc_mem_usage_of_occur(const vector<ClOffset>& toAdd) const;
    void     print_mem_usage_of_occur(uint64_t memUsage) const;
    void     print_linkin_data(const LinkInData link_in_data) const;
    OccSimplifier::LinkInData link_in_clauses(
        const vector<ClOffset>& toAdd
        , bool alsoOccur
        , uint32_t max_size
        , int64_t link_in_lit_limit
    );

    //Steps
    bool prepare_step();
    void run_steps();
    bool backward_sub_str();
    bool deal_with_added_long_and_bin(const bool main);
    void sort_occurs_and_set_abst();

    //Finish-up
    void finishUp(size_t origTrailSize);
    void add_back_to_solver();
    void remove_all_longs_from_watches();
    bool complete_clean_clause(Clause& ps);

    //Clause update
    lbool clean_clause(ClOffset c);
    void linkInClause(Clause& cl);
    void unlink_clause(ClOffset cc
        , bool drat = true
        , bool allow_empty_watch = false
        , bool only_set_is_removed = false
    );
    void free_clauses_to_free();

    Stats runStats;
    Stats globalStats;
};

inline const OccSimplifier::Stats& OccSimplifier::get_stats() const
{
    return globalStats;
}

inline const SubsumeStrengthen* OccSimplifier::get_sub_str() const
{
    return sub_str;
}

} //end namespace

#endif //SIMPLIFIER_H
