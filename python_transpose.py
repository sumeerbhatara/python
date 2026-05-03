# -*- coding: utf-8 -*-
"""
Created on Wed Oct 28 18:07:02 2020

@author: Steradian
"""
import numpy as np
import cupy as cp
import time

start_event = cp.cuda.stream.Event()
stop_event = cp.cuda.stream.Event()

NX = 128
NY = 16
NZ = 1024

x = np.arange(0, NX*NY*NZ).reshape(NX, NY, NZ)

start = time.time()
y = np.transpose(x, (2, 1, 0)).copy()
end = time.time()

print('Transpose time is {0:7.4f} msec'.format((end - start)*1000))

d_x = cp.asarray(x)

start_event.record()

d_y = cp.transpose(d_x, (2, 1, 0)).copy()

stop_event.record()
stop_event.synchronize()

transposeTime = cp.cuda.get_elapsed_time(start_event, stop_event)

y_cpu = cp.asnumpy(d_y)

print(np.allclose(y, y_cpu, atol=1e-10))

print('Transpose time in GPU is {0:7.4f} msec'.format(transposeTime))
