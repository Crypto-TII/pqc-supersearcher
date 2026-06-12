#!/usr/bin/sage -python
# -*- coding: utf8 -*-

# Generate table

import sys
sys.path.append('..')
from miscellaneous.utils import generate_table

if __name__ == '__main__':
    
    # csv_files = ['BATCH_1ST/SEARCHER2.csv', 'BATCH_1ST/SUPERSEARCHER2.csv',]
    # csv_files = ['BATCH_2ND/SEARCHER2.csv', 'BATCH_2ND/SUPERSEARCHER2.csv',]
    csv_files = ['BATCH_2ND/SEARCHER4.csv', 'BATCH_2ND/SUPERSEARCHER4.csv',]
    # csv_files = ['BATCH_3RD/SEARCHER12.csv', 'BATCH_3RD/SUPERSEARCHER12.csv',]
    # csv_files = ['BATCH_4TH/SEARCHER2.csv', 'BATCH_4TH/SUPERSEARCHER2.csv',]
    generate_table(csv_files)
