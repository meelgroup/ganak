/*
 Arjun

 Copyright (c) 2019-2020, Mate Soos and Kuldeep S. Meel. All rights reserved.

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
 */

#pragma once

#include <cerrno>
#include <cstring>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>
#include <set>
#include <string>
#include <cryptominisat5/dimacsparser.h>
#include <cryptominisat5/solvertypesmini.h>
#ifdef USE_ZLIB
#include <zlib.h>
#endif

using std::vector;
using std::set;
using std::cerr;
using std::cout;
using std::endl;

// Throws if the file is not a CNF. What is wrong in it was then printed by the parser.
template<typename T> void parse_cnf_file(const std::string& filename, T* holder,
        const std::unique_ptr<CMSat::FieldGen>& fg) {
    #ifndef USE_ZLIB
    FILE * in = filename == "-" ? stdin : fopen(filename.c_str(), "rb");
    CMSat::DimacsParser<CMSat::StreamBuffer<FILE*, CMSat::FN>, T> parser(holder, nullptr, 0, fg);
    #else
    gzFile in = filename == "-" ? gzdopen(fileno(stdin), "rb") : gzopen(filename.c_str(), "rb");
    CMSat::DimacsParser<CMSat::StreamBuffer<gzFile, CMSat::GZ>, T> parser(holder, nullptr, 0, fg);
    #endif
    if (in == nullptr) throw std::runtime_error("cannot open '" + filename + "': " + strerror(errno));

    const bool parsed = parser.parse_DIMACS(in, true);
    #ifndef USE_ZLIB
        fclose(in);
    #else
        int err = Z_OK;
        gzerror(in, &err);
        gzclose(in);
        if (err != Z_OK && err != Z_STREAM_END) throw std::runtime_error("'" + filename + "' is a damaged gzip file");
    #endif
    if (!parsed) throw std::runtime_error("cannot read '" + filename + "'");
}

template<typename T> void read_in_a_file(const std::string& filename,
        T* holder, bool& all_indep, const std::unique_ptr<CMSat::FieldGen>& fg) {
    try {
        parse_cnf_file(filename, holder, fg);
    } catch (const std::runtime_error& e) {
        cerr << "ERROR: " << e.what() << endl;
        std::exit(EXIT_FAILURE);
    }

    if (!holder->get_sampl_vars_set()) {
        holder->start_with_clean_sampl_vars();
        all_indep = true;
    } else {
        // Check if CNF has all vars as indep. Then its's all_indep
        set<uint32_t> tmp;
        for(auto const& s: holder->get_sampl_vars()) {
            if (s >= holder->nVars()) {
                cerr << "ERROR: Sampling var " << s+1 << " is larger than number of vars in formula: "
                    << holder->nVars() << endl;
                exit(EXIT_FAILURE);
            }
            tmp.insert(s);
        }
        if (tmp.size() == holder->nVars()) all_indep = true;
        if (!holder->get_opt_sampl_vars_set()) {
            holder->set_opt_sampl_vars(holder->get_sampl_vars());
        }
    }
}
