#!/bin/sh
gfortran -O2 -fdefault-real-8 -std=legacy -ffixed-line-length-none -o rk4_nr rk4_nr.f N_Recipe/rkdumb.f N_Recipe/rk4.f
./rk4_nr
