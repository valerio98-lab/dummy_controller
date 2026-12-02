#pragma once

#include <cstdlib>
#include <iostream>

#define CHECK(cond)                                                                \
    do {                                                                           \
        if (!(cond)) {                                                             \
            std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK fallito: " #cond  \
                      << "\n";                                                     \
            std::exit(1);                                                          \
        }                                                                          \
    } while (0)
