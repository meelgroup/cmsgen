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

#ifndef __VARDATA_H__
#define __VARDATA_H__

#include "constants.h"
#include "propby.h"
#include "avgcalc.h"

namespace CMSGen
{

struct VarData
{
    ///contains the decision level at which the assignment was made.
    uint32_t level = 0;
    double weight = 0.5;
    uint32_t cancelled = 0;

    //How many variables were propagated by deciding it, for each polarity
    double sum_props[2] = {0, 0};
    uint32_t num_decided[2] = {0, 0};

    //How often it was decided, and decided to TRUE, in unbiased samples
    float fair_decided = 0;
    float fair_true = 0;

    double learnt_prob = 1; //of the polarity it was last decided to, if it is picked as learnt

    //Reason this got propagated. NULL means decision/toplevel
    PropBy reason = PropBy();

    lbool assumption = l_Undef;

    ///The preferred polarity of each variable.
    bool polarity = false;
    bool is_bva = false;
    bool added_for_xor = false;
};

}

#endif //__VARDATA_H__
