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

// helper function to split a string at each instance of a given delimeter
std::vector<std::string> split(const std::string& s, char delimiter) {
    std::vector<std::string> tokens;
    std::string token;
    std::istringstream tokenStream(s);
    while (std::getline(tokenStream, token, delimiter)) {
        tokens.push_back(token);
    }
    return tokens;
}

// processes 2d datafile into a table
bool parse_2d(
    const std::string& filename, 
    std::vector<double>& first_col_vector, 
    std::vector<double>& header_vector, 
    std::vector<std::vector<double>>& data_matrix) {

    std::ifstream data_file(filename);
    if (!data_file.is_open()) {
        std::cerr << "Error: cannot open file" << filename << std::endl;
        return false;
    } 
    std::string data_line;
    std::getline(data_file, data_line);
    if (std::getline(data_file, data_line)) {
        std::vector<std::string> header_tokens = split(data_line, ',');
        for (size_t i = 1; i < header_tokens.size(); ++i) {
            if (!header_tokens[i].empty()) {
                header_vector.push_back(std::stod(header_tokens[i]));
            }
        }
    }

    while (std::getline(data_file, data_line)) {
        std::vector<std::string> tokens = split(data_line, ',');
        if (tokens.empty() || tokens[0].empty()) {
            continue;
        }
        first_col_vector.push_back(std::stod(tokens[0]));
        std::vector<double> row_data;
        for (size_t i = 1; i < tokens.size(); ++i) {
            if (!tokens.empty()) {
                row_data.push_back(std::stod(tokens[i]));
            }
        }
    }
    data_file.close();
    return true;
}

// processes a 3d datafile into a table
bool parse_3d(const std::string& filename, 
                std::vector<double>& first_col_vector, 
                std::vector<double>& header_vector, 
                std::vector<double>& separator_vector,
                std::vector<std::vector<std::vector<double>>>& data,
                const std::string separator) {
    std::ifstream data_file(filename);
    if (!data_file.is_open()) {
        std::cerr << "Error: cannot open file" << filename << std::endl;
        return false;
    }
    std::string line;
    while (data_file) {
        std::vector<std::vector<double>> current_block;
        bool block_started = false;
        while (std::getline(data_file, line)) {
            if (line.rfind(separator, 0) == 0) {
                std::vector<std::string> tokens = split(line, ',');
                if (tokens.size() > 1 && !tokens[1].empty()) {
                    separator_vector.push_back(std::stod(tokens[1]));
                    block_started = true;
                    break;
                }
            }
        }
        if (!block_started) {break;}
        std::getline(data_file, line);
        if (std::getline(data_file, line)) {
            std::vector<std::string> header_tokens = split(line, ',');
            for (size_t i = 0; i < header_tokens.size(); ++i) {
                if (!header_tokens[1].empty()) {
                    header_vector.push_back(std::stod(header_tokens[1]));
                }
            }
        }
        std::vector<std::vector<double>> data_matrix;
        while (std::getline(data_file, line) && !line.empty() && line.rfind(separator, 0) != 0) {
            std::vector<std::string> tokens = split(line, ',');
            if (tokens.empty() || tokens[0].empty()) {continue;}
            first_col_vector.push_back(std::stod(tokens[0]));
            std::vector<double> row_data;
            for (size_t i = 1; i < tokens.size(); ++i) {
                if (!tokens[i].empty()) {
                    row_data.push_back(std::stod(tokens[i]));
                }
            }
            data_matrix.push_back(row_data);
        }
        data.push_back(data_matrix);
        if (line.rfind(separator, 0) == 0) {
            data_file.seekg(-(line.length() + 2), std::ios_base::cur);
        }
    }
    data_file.close();
    return true;
}

#endif