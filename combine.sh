#!/bin/bash
#this combines all poolfiles of gen 41 into one to have a single input file to RELERNN. I am not sure what the input file size limit would be for ReLERNN, so I've limited it to one run per generation.
cd /kingdoms/gev/workspace9/nbaskara/pool_seq_data/filtered_pool
printf '%s\n' *41.pool > gen41_order.txt
cat *41.pool > gen41.pool
