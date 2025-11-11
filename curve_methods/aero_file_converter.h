#ifndef AERO_FILE_CONVERTER_H
#define AERO_FILE_CONVERTER_H

#include <iostream>
#include <vector>
#include <string>
#include <sstream>
#include <fstream>
#include <stdexcept>
#include <map>

// Data structs to store data
struct DataTable2D {
    std::vector<double> row_headers;   
    std::vector<double> col_headers;   
    std::vector<std::vector<double>> data; 
};

struct DataTable3D {
    std::vector<double> sep_headers;
    std::vector<double> row_headers;   
    std::vector<double> col_headers;   
    std::vector<std::vector<std::vector<double>>> data; 
};

std::vector<std::string> split(const std::string& s, char delimiter);

bool parse_2d(
    const std::string& filename, 
    std::vector<double>& first_col_vector, 
    std::vector<double>& header_vector, 
    std::vector<std::vector<double>>& data_matrix);

bool parse_3d(const std::string& filename, 
                std::vector<double>& first_col_vector, 
                std::vector<double>& header_vector, 
                std::vector<double>& separator_vector,
                std::vector<std::vector<std::vector<double>>>& data,
                const std::string separator);
    
#endif