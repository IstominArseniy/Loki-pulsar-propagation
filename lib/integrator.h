#pragma once

#include <functional>

double integrate (std::function<double(double)> func, double a, double b);
