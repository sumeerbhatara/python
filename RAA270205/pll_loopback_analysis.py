# -*- coding: utf-8 -*-
"""
Created on Wed Sep 28 18:40:54 2022

@author: Admin
"""
import numpy as np
import matplotlib.pyplot as plt
import mplcursors

plt.style.use('ggplot')

plt.rcParams.update({
    "text.usetex": False,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset":'cm'})


x = np.load('D:/Users/Sumeer/python/RAA270205/pll_loop_back/Radar_Data_TD_ph_shift_40_ramps_22_5MHz_offset.npy')
X = np.fft.fft(x, axis=0)

ang = np.unwrap(np.angle(X[409, :, :]))
cal_data = np.load('D:/Users/Sumeer/python/RAA270205/pll_loop_back/Radar_Data_TD_no_ph_shift_40_ramps_22_5MHz_offset.npy')
cal_data_fft = np.fft.fft(cal_data, axis=0)

fig, axs = plt.subplots(1, 1, num=1)
plt0 = axs.plot(20*np.log10(np.abs(cal_data_fft[:,1:4,0])))

def show_annotation1(sel):
    xi, yi = sel.target
    xi = int(xi)
    sel.annotation.set_text(f"bin = {xi:4d}\ny = {yi:.3f}\n")

c1 = mplcursors.cursor(plt0)
c1.connect('add', show_annotation1)

cal_ang = np.unwrap(np.angle(cal_data_fft[409, :, :]))

calibrated_ang = np.zeros((4,40))
calibrated_ang[0,:] = ang[0,:] - cal_ang[0,:]
calibrated_ang[1,:] = ang[1,:] - cal_ang[1,:]
calibrated_ang[2,:] = ang[2,:] - cal_ang[2,:]
calibrated_ang[3,:] = ang[3,:] - cal_ang[3,:]

calibrated_ang[2,:] = calibrated_ang[2,:]+2*np.pi
calibrated_ang[1,:] = calibrated_ang[1,:]+2*np.pi
calibrated_ang = calibrated_ang - calibrated_ang[:,0][:,None]

plt.figure(2)
plt.plot(calibrated_ang.T*180/np.pi, '-o')
plt.legend(['RX0', 'RX1', 'RX2', 'RX3'])

dat = np.load('D:/Users/Sumeer/python/RAA270205/pll_loop_back/Radar_Data_TD_FMCW_78_2Ghz_phshift.npy')
dat_fft = np.fft.fft(dat, axis=0)
ang = np.unwrap(np.angle(dat_fft[11,:,:]))
ang1 = ang - ang[:,0][:,None]
plt.plot(ang1.T*180/np.pi, 'o-')
