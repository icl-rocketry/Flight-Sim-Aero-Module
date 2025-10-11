#include <iostream>
#include <vector>
#include <string>
#include <sstream>
#include <fstream>
#include <stdexcept>
#include <map>

struct DataTable {
    std::vector<double> row_headers;   
    std::vector<double> col_headers;   
    std::vector<std::vector<double>> data; 
};

using TableRow = std::vector<double>;
using Table = std::vector<TableRow>;
using TableStack = std::vector<Table>;
using TableMap3D = std::map<double, TableStack>;

std::vector<std::string> split(const std::string& s, char delimeter, std::vector<double>& vars) {
    std::vector<std::string> tokens;
    std::string token;
    std::istringstream tokenstream(s);
    while (std::getline(tokenstream, token, delimeter)) {
        tokens.push_back(token);
    }
    return tokens;
}

Table parse_2d(std::string filename) {
    std::ifstream data_file(filename);
    if (!data_file.is_open()) {
        std::cerr << "Error: cannot open file" << std::endl;
    }
    Table data_table; 
    std::string data_line;
    double value;
    while (std::getline(data_file, data_line)) {
        data_line = trim(data_line);
        if (data_line.empty()) continue;
        std::stringstream ss;
        TableRow row;
        ss << data_line;
        while (ss >> value) {
            row.push_back(value);
        }
        data_table.push_back(row);
    }
    return data_table;
}

std::vector<std::string> split(const std::string& s, char delimiter) {
    std::vector<std::string> tokens;
    std::string token;
    std::istringstream tokenStream(s);
    while (std::getline(tokenStream, token, delimiter)) {
        tokens.push_back(token);
    }
    return tokens;
}

TableStack parse_3d(std::string filename, char delimeter) {
    std::ifstream data_file(filename);
    if (!data_file.is_open()) {
        std::cerr << "Error: cannot open file" << std::endl;
    }
    TableStack threed_table;
    std::string file_as_string;
    data_file >> file_as_string;
    std::vector<std::string> tables = split(file_as_string, delimeter);
    for (std::vector<std::string>::iterator vIt_1 = tables.begin(); vIt_1 != tables.end(); ++vIt_1) {
        Table twod_table;
        std::string table = *vIt_1;
        std::vector<std::string> lines = split(*vIt_1, '/n');
        for (std::vector<std::string>::iterator vIt_2 = lines.begin(); vIt_2 != lines.end(); ++vIt_2) {
            TableRow row;
            std::istringstream ss(*vIt_2);
            double value;
            while (ss >> value) {
                row.push_back(value);
            }
            twod_table.push_back(row);
        threed_table.push_back(twod_table);
        }
    }
    return ;
}

std::string trim(const std::string& str) {
    size_t first = str.find_first_not_of(" \t\n\r");
    if (std::string::npos == first) return str;
    size_t last = str.find_last_not_of(" \t\n\r");
    return str.substr(first, (last - first + 1));
}

SimpleTable parseSimpleCSV(std::istream& input) {
    SimpleTable table;
    std::string line;
    while (std::getline(input, line)) {
        line = trim(line);
        if (line.empty()) continue;

        std::vector<std::string> tokens = split(line, ',');
        std::vector<double> row;
        for (const auto& token : tokens) {
            if (!token.empty()) {
                row.push_back(std::stod(token));
            }
        }
        table.push_back(row);
    }
    return table;
}

InterpolationTable parseInterpolationTableCSV(std::istream& input) {
     table;
    std::string line;

    // 1. Skip the first header line (e.g., "M,F,,,,,,")
    std::getline(input, line);

    // 2. Read the column headers from the second line
    std::getline(input, line);
    std::vector<std::string> col_header_tokens = split(trim(line), ',');
    for (size_t i = 1; i < col_header_tokens.size(); ++i) { // Skip the first element (e.g., "alpha")
        if(!col_header_tokens[i].empty())
            table.col_headers.push_back(std::stod(col_header_tokens[i]));
    }

    // 3. Read the data rows
    while (std::getline(input, line)) {
        line = trim(line);
        if (line.empty()) continue;

        std::vector<std::string> tokens = split(line, ',');
        if (tokens.size() < 2) continue;

        // First element is the row header
        table.row_headers.push_back(std::stod(tokens[0]));

        // The rest are data
        std::vector<double> data_row;
        for (size_t i = 1; i < tokens.size(); ++i) {
             if(!tokens[i].empty())
                data_row.push_back(std::stod(tokens[i]));
        }
        table.data.push_back(data_row);
    }
    return table;
}