#ifndef INTERPOLATION_H
#define INTERPOLATION_H

#include <vector>
#include <cstddef>
#include <cmath>

size_t findClosestIndexBelow(const std::vector<double>& vec, double target);

double interp2(
    std::vector<std::vector<double>> data_mat, 
    std::vector<double> row_headers, 
    std::vector<double> col_headers, 
    const double x, 
    const double y);

double interp3(
    const std::vector<std::vector<std::vector<double>>> data_mats, 
    const std::vector<double> row_headers, 
    const std::vector<double> col_headers,
    const std::vector<double> separators,
    const double x,
    const double y,
    const double z);
#endif