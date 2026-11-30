// Useful functions and methods
//
// ---------------------------------------------------------------------------
// Author:       Daniel Winney (2024)
// Affiliation:  Universitat Bonn
//               Helmholtz Institute (HISKP)
// Email:        daniel.winney@gmail.com
// ---------------------------------------------------------------------------

#ifndef UTILITIES_HPP
#define UTILITIES_HPP

#include <cmath>
#include <ios>
#include <iostream>
#include <iomanip>
#include <vector>
#include <string>
#include <sstream>
#include <fstream>
#include <functional>

#include "jpacUtils/print.hpp"
#include "jpacUtils/math.hpp"

using namespace jpacUtils;

namespace iterateKT
{
    using jpacUtils::complex;
    using jpacUtils::to_string;

    // ---------------------------------------------------------------------------
    
    // Importing data sets we'll need to be able to find the /data/ directory from the 
    // top level one. Thus we need to be able to access the appropriate environment variable
    inline std::string main_dir()
    {
       // Find the correct data file using the top level repo directory
        std::string top_dir;
        char const * env = std::getenv("ITERATEKT");
        if ( env == NULL || std::string(env) == "" )
        {
            return error("main_dir(): Cannot find environment variable ITERATEKT!", "");
        }
        return std::string(env);  
    };

    // Another directory that comes up often is the data folder
    inline std::string analysis_dir(){ return main_dir() + "/analysis/"; };
};
// ---------------------------------------------------------------------------

#endif