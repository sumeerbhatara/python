# -*- coding: utf-8 -*-
"""
Created on Tue Apr 14 17:44:10 2020

@author: Steradian
"""

from multiprocessing import Pool

def f(x):
    return x*x

if __name__ == '__main__':
    with Pool(5) as p:
        print(p.map(f, [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]))