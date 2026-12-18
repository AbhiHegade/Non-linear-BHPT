#include <cassert>
#include <fstream>
using std::ifstream;
#include <iostream>
using std::cout;
using std::endl;
#include <string>
using std::string;
#include <iomanip>
#include <fstream>
#include<cassert>

#include "sim_params.hpp"
/*===========================================================================*/
void Sim_params::read_sim_params(const string output_dir)
{
   ifstream infile(output_dir+"/sim_params.txt");
   if (!infile) {
      throw std::runtime_error("Cannot open parameter file: " + output_dir + "/sim_params.txt");
   }

   string key, val;

   while (infile >> key) {
      if (!(infile >> val)) {
         throw std::runtime_error("Missing value for parameter: " + key);
      }
      parameters[key] = val;
   }
}
/*===========================================================================*/
Sim_params::Sim_params(const string output_dir)
{  
   read_sim_params(output_dir);
}
/*============================================================================*/
Sim_params::~Sim_params(void)
{
}
/*============================================================================*/

/*============================================================================*/
