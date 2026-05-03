# -*- coding: utf-8 -*-
"""
Created on Sat Jun  5 11:11:47 2021

@author: Steradian
"""
import numpy as np
import matplotlib.pyplot as plt

data = np.load('Radar_Data_15_IP62_1000MHz_1K.npy')
nrbins = data.shape[0]
data_3D = data.reshape(nrbins, 250, 16)
data_3D = data.reshape(nrbins, 250, 16).swapaxes(2,1)
data_3D = data.reshape(nrbins, 250, 16).swapaxes(2,1).reshape(nrbins,16,25,10)

ang = np.unwrap(np.angle(data_3D[13, :, :, :]), axis=2)
ang.shape
angn = ang - ang[:,:,0][:,:,None]
angn.shape
plt.plot(angn[0,:,:].T)
plt.plot(np.rad2deg(angn[0,:,:].T))
plt.plot(np.rad2deg(angn[1,:,:].T))
angn.shape
#plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)))
angn.shape
#plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,0:25]))
#plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,25:50]))
plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,50:75]))
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))
# k = 4
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))
# k = 5
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))
# k = 6
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))
# k = 7
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))
# k = 8
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))
# k = 9
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))
# k = 10
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))
# k = 11
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))
# k = 12
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))
# k = 13
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))
# k = 14
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))
# k = 15
# plt.plot(np.rad2deg(angn.swapaxes(2,0).reshape(10,16*25)[:,k*25:k*25+25]))