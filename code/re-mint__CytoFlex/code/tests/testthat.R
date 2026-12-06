# Purpose: Trigger the testthat framework during R CMD check
# Author: Babak Eric Jadidzadeh Comillas
# Date: November 2, 2026
# Version: 0.1.0
# Bugs and Issues: None known

library(testthat)
library(CytoFlex)

test_check("CytoFlex")

# [END]