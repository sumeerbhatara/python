# -*- coding: utf-8 -*-
"""
Created on Sun Apr 19 20:24:06 2020

@author: Steradian
"""

import ctypes
import numpy as np
from matplotlib import rcParams
rcParams['font.family'] = 'sans-serif'
rcParams['font.sans-serif']  = 'Arial'

import matplotlib.pyplot as plt

array = (ctypes.c_float * 100)()

plt.style.use('ggplot')

numClusters = 10

clusterLoc = np.array([[20,40,60,80,100,120,140,160,180,200],[10,30,50,70,90,110,130,150,170,190]])
clusterNumPts = np.random.randint(3,15,numClusters)
totalPoints = 256

remPts = 0#totalPoints - np.sum(clusterNumPts)
samples = np.empty((0,2))

for i in range(numClusters):
    samples_x = np.random.randn(clusterNumPts[i]) + clusterLoc[0,i]
    samples_y = np.random.randn(clusterNumPts[i]) + clusterLoc[1,i]
    
    for x,y in zip(samples_x, samples_y):
        samples = np.vstack((samples, [x, y]))

samples_x = 10*np.random.randn(remPts) + 60
samples_y = 10*np.random.randn(remPts) + 80

for x,y in zip(samples_x, samples_y):
    samples = np.vstack((samples, [x, y]))
        
plt.close('all')
plt.figure(1)
plt.clf()    
plt.scatter(samples[:,0], samples[:,1], color='tab:purple', marker='.')
