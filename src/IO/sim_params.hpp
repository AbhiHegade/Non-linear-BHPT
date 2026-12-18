#ifndef _READ_PARAM_FILE_HPP_
#define _READ_PARAM_FILE_HPP_

#include<string>
#include <map>
#include <sstream>
#include <stdexcept>

class Sim_params
{
public:
//-----------
//------------------------------------------------------------------------------
  Sim_params(const std::string output_dir);
//------------------------------------------------------------------------------
  ~Sim_params(void);
//------------------------------------------------------------------------------

  template <typename T>
    T getParameter(const std::string& key) const {
        auto it = parameters.find(key);
        if (it == parameters.end()) {
            throw std::runtime_error("Parameter not found: " + key);
        }
        
        T value;
        std::stringstream ss(it->second);
        if (!(ss >> value)) {
            throw std::runtime_error("Failed to convert parameter: " + key);
        }
        ss >> std::ws;
        if (!ss.eof()) {
            throw std::runtime_error("Unexpected trailing characters in parameter: " + key);
        }
        return value;
    }
private:
  std::map<std::string, std::string> parameters;
   void read_sim_params(const std::string output_dir);

};

#endif
