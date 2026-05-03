"""
Created on Wed Oct 28 18:07:02 2020

@author: Steradian
"""
import numpy as np
import numpy.matlib
import cupy as cp

start_event = cp.cuda.stream.Event()
stop_event = cp.cuda.stream.Event()

NX = 128
NY = 16
NZ = 1024

sig = np.arange(0, NZ).astype(float)
x_sig = np.matlib.repmat(sig, NX, NY).astype(float)
x_sig = x_sig.reshape(NX, NY, NZ)

for i in np.arange(NX):
    for j in np.arange(12):
        x_sig[i, j + 4, :] = np.zeros((1, NZ))

x_sig = x_sig/100

win = np.hamming(NZ).reshape(1, NZ) * np.hamming(NX).reshape(NX, 1)

for j in np.arange(NY):
    x_sig[:, j, :] = x_sig[:, j, :] * win

x1 = np.fft.fftn(x_sig, axes=(0, 1, 2))

d_x = cp.asarray(x_sig)

start_event.record()

d_x1 = cp.fft.fftn(d_x, axes=(0, 1, 2))

stop_event.record()
stop_event.synchronize()

x1_gpu = cp.asnumpy(d_x1)

fftTime = cp.cuda.get_elapsed_time(start_event, stop_event)

print(np.allclose(x1_gpu, x1, atol=1e-10))

print('FFT time in GPU is {0:7.4f} msec'.format(fftTime))
