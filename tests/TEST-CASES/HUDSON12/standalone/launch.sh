#!/usr/bin/env bash

# Example with NANUQ running on 28 cores

mpirun -n 28 ./nanuq.exe : -n 2 ./xios_server.exe
