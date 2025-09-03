#ifndef _READ_CONFIG
#define _READ_CONFIG

#include <algorithm>
#include <boost/algorithm/string/classification.hpp>
#include <boost/algorithm/string/replace.hpp>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <string>
#include <vector>


typedef std::map<std::string, std::vector<std::string>> config_map;


config_map read_config_file(std::string config_filepath, bool print_inputs);


void selection_master(std::string config_filepath, int operation_option, double b0bsacp_fixed[2]);

#endif
