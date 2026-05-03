# -*- coding: utf-8 -*-
"""
Created on Wed Sep 25 18:09:00 2019

@author: Sumeer
"""

import numpy as np

from matplotlib import rcParams
import scipy.signal as sps
rcParams['font.family'] = 'sans-serif'
rcParams['font.sans-serif'] = ['Arial']
import matplotlib.pyplot as plt

plt.style.use('ggplot')

plt.close('all')

time_domain = 1

count = 1
subplot_count = 1

num_chirps = 32
num_samples = 1024

#fname =  ['dfe_1_0_dump.txt', 'dfe_1_1_dump.txt', 'dfe_1_2_dump.txt', 'dfe_1_3_dump.txt',
#          'dfe_2_0_dump.txt', 'dfe_2_1_dump.txt', 'dfe_2_2_dump.txt', 'dfe_2_3_dump.txt',
#          'dfe_3_0_dump.txt', 'dfe_3_1_dump.txt', 'dfe_3_2_dump.txt', 'dfe_3_3_dump.txt',
#          'dfe_4_0_dump.txt', 'dfe_4_1_dump.txt', 'dfe_4_2_dump.txt', 'dfe_4_3_dump.txt']

fname = ['dfe_dump_1_0.txt', 'dfe_dump_1_1.txt', 'dfe_dump_1_2.txt', 'dfe_dump_1_3.txt']
#fname = ['dfe_dump_2_0.txt', 'dfe_dump_2_1.txt', 'dfe_dump_2_2.txt', 'dfe_dump_2_3.txt']
def plot_filedata(file):
    data = np.loadtxt(file , delimiter=',', skiprows=0, dtype=np.int16)
    di = data[0::2]
    dq = data[1::2]

    di = di.copy(order='C')
    dq = dq.copy(order='C')

    if (time_domain == 0):
        di_float16 = np.frombuffer(di, dtype=np.float16)
        dq_float16 = np.frombuffer(dq, dtype=np.float16)

    d = di + (1j*dq)

    if (time_domain == 0):
        d_float16 = di_float16 + (1j*dq_float16)

        rfft_data_2d = d_float16.reshape(num_chirps, num_samples)

        rfft_data_2d_T = rfft_data_2d.T
        plt.subplot(1,4,subplot_count)


        plt.plot(20*np.log10(np.abs(rfft_data_2d_T[:, 1::2])))
        plt.title(file)
        plt.axis([0, 1024, -100, -20])
    else:
        td_data = d.reshape(num_chirps, num_samples)

        plt.subplot(1,4,subplot_count)
        #plt.plot(np.real(td_data.T[:,:]))
        #plt.plot(np.imag(td_data.T[:,:]))

        #fd_data = np.fft.fft(td_data[:, 100:])

        #td_data = d.reshape(num_chirps, num_samples)

        #plt.subplot(1,4,subplot_count)
        #plt.plot(np.real(td_data.T[:,0]))
        #plt.plot(np.imag(td_data.T[:,0]))

        #win_data = sps.blackmanharris(num_samples + 1)[:-1]
        win_data = np.hstack((np.zeros(120), np.hanning(904)))
        td_data1 = win_data[:,None] * td_data.T[:,:]

        fd_data = np.fft.fft(td_data1, axis=0)

        fd_data_avg = np.mean((np.abs(fd_data))**2, axis=1)

        plt.plot(10*np.log10(fd_data_avg[0:512]))
        plt.axis([0, 512, 30, 100])

        plt.title(file)


for file in fname:
    #if (count == 1):
    #    plt.figure()
    plot_filedata(file)
    count += 1
    subplot_count += 1

#    if (subplot_count >= 5):
#        subplot_count = 1