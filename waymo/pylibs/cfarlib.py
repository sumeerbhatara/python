# -*- coding: utf-8 -*-
"""
Created on Tue Feb  5 14:40:46 2019

@author   : Sachin Bharadwaj 
@Comments : CFAR library, currently plan to implement CFAR-CA, CFAR-SO, CFAR-GO, CFAR-OS versions, both 1D & 2D
"""

import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from matplotlib import cm
from matplotlib.colors import Normalize

plt.close('all')

#def CFAR_CA_1D(x, num_train, num_guard, rate_fa):
#    '''
#    Inputs [1] x : input signal vector
#           [2] num_train: number of cells from where noise power is estimated (include both sides around cell under test)
#           [3] num_gaurd: number of gaurd bands around cell under test (include both sides around cell under test)
#           [4] rate_fa: Target false alarm probability
#           
#    Outputs [1] peak_idx (locations of peaks in input signal) as np.array
#    '''
#    
#    num_cells = x.size
#    num_train_half = round(num_train / 2)
#    num_guard_half = round(num_guard / 2)
#    num_side = num_train_half + num_guard_half # one-side
# 
#    alpha = num_train*(rate_fa**(-1/num_train) - 1) # threshold factor
#    
#    peak_idx = []
#    for i in range(num_side+1, num_cells - num_side -1):
#        #find all local peaks in current window around CUT (cell under test)
#        data        = x[i-num_side:i+num_side+1]
#        data_rshift = x[i-num_side+1:i+num_side+2]
#        data_lshift = x[i-num_side-1:i+num_side]
#        indd = np.logical_and(data>data_rshift, data>data_lshift)
#        indd1 = np.where(indd>0)[0]
#        
#        if ((np.sum(indd) == 0) or (i not in i-num_side+indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
#            continue
#       
##        if i != i-num_side+np.argmax(x[i-num_side:i+num_side+1]): # if it not a peak in current search range, continue
##            continue
#        
#        sum1 = np.sum(x[i-num_side:i+num_side+1])
#        sum2 = np.sum(x[i-num_guard_half:i+num_guard_half+1]) 
#        p_noise = (sum1 - sum2) / num_train # average estimated noise power
#        threshold = alpha * p_noise # choose the threshold to achieve PFA
#        
#        if x[i] > threshold: 
#            peak_idx.append(i)
#    
#    peak_idx = np.array(peak_idx, dtype=int)
#    
#    return peak_idx

def CFAR_CA_1D(x, num_train, num_guard, rate_fa, mode):
    '''
    Inputs [1] x : input signal vector
           [2] num_train: number of cells from where noise power is estimated (include both sides around cell under test)
           [3] num_gaurd: number of gaurd bands around cell under test (include both sides around cell under test)
           [4] rate_fa: Target false alarm probability
           [5] mode: if 0, then data is assumed to be cyclic else data is not cyclic
           
    Outputs [1] peak_idx (locations of peaks in input signal) as np.array
    '''
    
    num_cells = x.size
    num_train_half = round(num_train / 2)
    num_guard_half = round(num_guard / 2)
    num_side = num_train_half + num_guard_half # one-side
 
    alpha = num_train*(rate_fa**(-1/num_train) - 1) # threshold factor
    peak_idx = []
    
    if mode==0:
        # since FFT is periodic, construct train+gaurd around edges
        x_start = x[0:num_side+1]
        x_end   = x[num_cells-num_side-1::]
        x_new   = np.hstack((x_end, x, x_start))
        num_cells_new = x_new.size       
        
        for i in range(num_side+1, num_cells_new - num_side -2): # scan in x_new
            #find all local peaks in current window around CUT (cell under test)            
            data = x_new[i-num_side:i+num_side+1]
            data_rshift = x_new[i-num_side+1:i+num_side+2]
            data_lshift = x_new[i-num_side-1:i+num_side]
            indd = np.logical_and(data>data_rshift, data>data_lshift)
            indd1 = np.where(indd>0)[0]
            
            if ((np.sum(indd) == 0) or (i not in i-num_side+indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
                continue
            
    #        if i != i-num_side+np.argmax(x[i-num_side:i+num_side+1]): # if it not a peak in current search range, continue
    #            continue
            
            noise_left  = np.sum(x_new[i-num_side:i-num_guard_half])
            noise_right = np.sum(x_new[i+num_guard_half+1:i+num_side+1])
            p_noise     = (noise_left + noise_right)/num_train # noise power is minimum of two sides
            
            threshold = alpha * p_noise # choose the threshold to achieve PFA
            
            if x_new[i] > threshold: 
                peak_idx.append(i-num_side-1) # store index corresponding to x
                
    else: # input data is not periodic
        for i in range(0, num_cells): # scan in x
#            print(i)
#            if(i==4):
#                print('Here')
            if(i-num_side <= 0): #complete data is not there on left side
                data = x[0:i+num_side+1]
                # locate peak in data
                #data_rshift = x[i+1:i+num_side+2]
#                if(i==0): # index0 has no data on left
#                    data_lshift = np.hstack((0,x[0:i+num_side])) # add 0 sample on left
#                else:
#                    data_lshift = x[i-1:i+num_side]
                data_rshift = x[1:i+num_side+2]
                data_lshift = np.hstack((0,x[0:i+num_side])) # add 0 sample on left
                indd = np.logical_and(data>data_rshift, data>data_lshift)
                indd1 = np.where(indd>0)[0]
                
                if(i<=num_guard_half): # there is no sample to estimate noise on left side
                    noise_left_samples = 0
                else:
                    noise_left_samples = x[0:i-num_guard_half]
                
                noise_right_samples = x[i+num_guard_half+1:i+num_side+1]
                
            elif(i+num_side >= num_cells-1): # complete data is not there on right side
                data = x[i-num_side::]
                # locate peak in data
                data_lshift = x[i-num_side-1:-1]
#                if(i==num_cells-1): # there is no sample to right of last cell
#                    data_rshift = np.hstack((x[i-num_side+1::],0)) # add 0 sample on right
#                else:
#                    data_rshift = x[i-num_side+1:i-num_side+2]
                data_rshift = np.hstack((x[i-num_side+1::],0))
                indd = np.logical_and(data>data_rshift, data>data_lshift)
                indd1 = np.where(indd>0)[0]
                
                noise_left_samples  = x[i-num_side:i-num_guard_half]
                if(i+num_guard_half >= (num_cells-1)): # there are no noise cells to right
                    noise_right_samples = 0
                else:
                    noise_right_samples = x[i+num_guard_half+1::]
                
            else:
                data = x[i-num_side:i+num_side+1]
                # locate peak in data
                data_lshift = x[i-num_side-1:i+num_side]
                data_rshift = x[i-num_side+1:i+num_side+2]
                indd = np.logical_and(data>data_rshift, data>data_lshift)
                indd1 = np.where(indd>0)[0]
                noise_left_samples  = x[i-num_side:i-num_guard_half]
                noise_right_samples = x[i+num_guard_half+1:i+num_side+1]
            
            # check conditions whether to continue or move to next loop iteration
            if(i-num_side < 0):
                if ((np.sum(indd) == 0) or (i not in indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
                    continue
            else:
                if ((np.sum(indd) == 0) or (i not in i-num_side+indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
                    continue
                
            
            p_noise     = np.mean(np.hstack((noise_left_samples, noise_right_samples))) # noise power is minimum of two sides
            
            threshold = alpha * p_noise # choose the threshold to achieve PFA
            
            if x[i] > threshold: 
                peak_idx.append(i) # store index corresponding to x
                
    
    peak_idx = np.array(peak_idx, dtype=int)
    
    return peak_idx

def CFAR_CA_2D_suboptimal(x, num_train_x, num_guard_x, num_train_y, num_guard_y, rate_fa_x, rate_fa_y, mode2D):
    '''
    Comments :  This is a sub-optimal implementation of CFAR2D, where 2 CFAR1D are run for every row and every column
    and only those peaks which exists in both row wise CFARs and column wise CFARs survives. This is not a full-fledged
    2D CFAR since diagonal and antidiagonal elements are not a part of window for CUT (cell under test)
    Inputs [1] x : input signal matrix (MxN)
           [2] num_train: number of cells from where noise power is estimated (include both sides around cell under test)
           [3] num_gaurd: number of gaurd bands around cell under test (include both sides around cell under test)
           [4] rate_fa: Target false alarm probability
           [5] mode2D : 2 length binary vector where 1st entry correspond to mode for RowDimension and 2nd entry corresponds to mode for ColumnDimension
           
    Outputs [1] peak_idx (locations of peaks in input signal) as np.array (2D array)
    '''
    
    
    M, N = x.shape #M: number of rows, N: number of columns
    peak_idx_rows = []
    peak_idx_cols = []
    cnt1 = 0
    cnt2 = 0
    for i in range(0,M): # for every row
        # dummy code
#        if i>=28:
#            print("Here..!")
        idx = CFAR_CA_1D(x=x[i,:], num_train=num_train_x, num_guard=num_guard_x, rate_fa=rate_fa_x, mode=mode2D[0])
        tmp = np.array(np.meshgrid(i,idx)).T.reshape(-1,2)
        peak_idx_rows.append(tmp)
        cnt1 += tmp.shape[0]
     
    for i in range(0,N): # for every column
        # dummy code
#        if i>=117:
#            print("Here..!")
        idx = CFAR_CA_1D(x=x[:,i], num_train=num_train_y, num_guard=num_guard_y, rate_fa=rate_fa_y, mode=mode2D[1])
        tmp = np.array(np.meshgrid(idx,i)).T.reshape(-1,2)
        peak_idx_cols.append(tmp)
        cnt2 += tmp.shape[0]
        
    arr1 = np.zeros((cnt1,2), dtype=np.int)
    arr2 = np.zeros((cnt2,2), dtype=np.int)
    cnt3 = 0
    cnt4 = 0
    for i in range(len(peak_idx_rows)):
        data = peak_idx_rows[i] #2D array
        arr1[cnt3:cnt3+data.shape[0],:] = data
        cnt3 = cnt3+data.shape[0]
        
    for i in range(len(peak_idx_cols)):
        data = peak_idx_cols[i] #2D array
        arr2[cnt4:cnt4+data.shape[0],:] = data
        cnt4 = cnt4+data.shape[0]
    
    # find common peaks (which exist both in peak_idx_rows and peak_idx_cols)
    aset = set([tuple(x) for x in arr1])
    bset = set([tuple(x) for x in arr2])
    peak_idx = np.array([x for x in aset & bset], dtype=int)
        
    return peak_idx

#def CFAR_SO_1D(x, num_train, num_guard, rate_fa):
#    '''
#    Inputs [1] x : input signal vector
#           [2] num_train: number of cells from where noise power is estimated (include both sides around cell under test)
#           [3] num_gaurd: number of gaurd bands around cell under test (include both sides around cell under test)
#           [4] rate_fa: Target false alarm probability
#           
#    Outputs [1] peak_idx (locations of peaks in input signal) as np.array
#    '''
#    
#    num_cells = x.size
#    num_train_half = round(num_train / 2)
#    num_guard_half = round(num_guard / 2)
#    num_side = num_train_half + num_guard_half # one-side
# 
#    alpha = num_train*(rate_fa**(-1/num_train) - 1) # threshold factor
#    
#    peak_idx = []
#    for i in range(num_side+1, num_cells - num_side -1):
#        #find all local peaks in current window around CUT (cell under test)
#        data        = x[i-num_side:i+num_side+1]
#        data_rshift = x[i-num_side+1:i+num_side+2]
#        data_lshift = x[i-num_side-1:i+num_side]
#        indd = np.logical_and(data>data_rshift, data>data_lshift)
#        indd1 = np.where(indd>0)[0]
#        
#        if ((np.sum(indd) == 0) or (i not in i-num_side+indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
#            continue
#        
##        if i != i-num_side+np.argmax(x[i-num_side:i+num_side+1]): # if it not a peak in current search range, continue
##            continue
#        
#        noise_left  = np.sum(x[i-num_side:i-num_guard_half])
#        noise_right = np.sum(x[i+num_guard_half+1:i+num_side+1])
#        p_noise     = np.minimum(noise_left, noise_right)/num_train_half # noise power is minimum of two sides
#        
#        threshold = alpha * p_noise # choose the threshold to achieve PFA
#        
#        if x[i] > threshold: 
#            peak_idx.append(i)
#    
#    peak_idx = np.array(peak_idx, dtype=int)
#    
#    return peak_idx

def CFAR_SO_1D(x, num_train, num_guard, rate_fa, mode):
    '''
    Inputs [1] x : input signal vector
           [2] num_train: number of cells from where noise power is estimated (include both sides around cell under test)
           [3] num_gaurd: number of gaurd bands around cell under test (include both sides around cell under test)
           [4] rate_fa: Target false alarm probability
           [5] mode: if 0, then data is assumed to be cyclic else data is not cyclic
           
    Outputs [1] peak_idx (locations of peaks in input signal) as np.array
    '''
    
    num_cells = x.size
    num_train_half = round(num_train / 2)
    num_guard_half = round(num_guard / 2)
    num_side = num_train_half + num_guard_half # one-side
 
    alpha = num_train*(rate_fa**(-1/num_train) - 1) # threshold factor
    peak_idx = []
    
    if mode==0:
        # since FFT is periodic, construct train+gaurd around edges
        x_start = x[0:num_side+1]
        x_end   = x[num_cells-num_side-1::]
        x_new   = np.hstack((x_end, x, x_start))
        num_cells_new = x_new.size       
        
        for i in range(num_side+1, num_cells_new - num_side -2): # scan in x_new
            #find all local peaks in current window around CUT (cell under test)            
            data = x_new[i-num_side:i+num_side+1]
            data_rshift = x_new[i-num_side+1:i+num_side+2]
            data_lshift = x_new[i-num_side-1:i+num_side]
            indd = np.logical_and(data>data_rshift, data>data_lshift)
            indd1 = np.where(indd>0)[0]
            
            if ((np.sum(indd) == 0) or (i not in i-num_side+indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
                continue
            
    #        if i != i-num_side+np.argmax(x[i-num_side:i+num_side+1]): # if it not a peak in current search range, continue
    #            continue
            
            noise_left  = np.mean(x_new[i-num_side:i-num_guard_half])
            noise_right = np.mean(x_new[i+num_guard_half+1:i+num_side+1])
            p_noise     = np.minimum(noise_left, noise_right) # noise power is minimum of two sides
            
            threshold = alpha * p_noise # choose the threshold to achieve PFA
            
            if x_new[i] > threshold: 
                peak_idx.append(i-num_side-1) # store index corresponding to x
                
    else: # input data is not periodic
        for i in range(0, num_cells): # scan in x
#            print(i)
#            if(i==4):
#                print('Here')
            if(i-num_side <= 0): #complete data is not there on left side
                data = x[0:i+num_side+1]
                # locate peak in data
                #data_rshift = x[i+1:i+num_side+2]
#                if(i==0): # index0 has no data on left
#                    data_lshift = np.hstack((0,x[0:i+num_side])) # add 0 sample on left
#                else:
#                    data_lshift = x[i-1:i+num_side]
                data_rshift = x[1:i+num_side+2]
                data_lshift = np.hstack((0,x[0:i+num_side])) # add 0 sample on left
                indd = np.logical_and(data>data_rshift, data>data_lshift)
                indd1 = np.where(indd>0)[0]
                
                if(i<=num_guard_half): # there is no sample to estimate noise on left side
                    noise_left = 0
                else:
                    noise_left = np.mean(x[0:i-num_guard_half])
                
                noise_right = np.mean(x[i+num_guard_half+1:i+num_side+1])
                
            elif(i+num_side >= num_cells-1): # complete data is not there on right side
                data = x[i-num_side::]
                # locate peak in data
                data_lshift = x[i-num_side-1:-1]
#                if(i==num_cells-1): # there is no sample to right of last cell
#                    data_rshift = np.hstack((x[i-num_side+1::],0)) # add 0 sample on right
#                else:
#                    data_rshift = x[i-num_side+1:i-num_side+2]
                data_rshift = np.hstack((x[i-num_side+1::],0))
                indd = np.logical_and(data>data_rshift, data>data_lshift)
                indd1 = np.where(indd>0)[0]
                
                noise_left  = np.mean(x[i-num_side:i-num_guard_half])
                if(i+num_guard_half >= (num_cells-1)): # there are no noise cells to right
                    noise_right = 0
                else:
                    noise_right = np.mean(x[i+num_guard_half+1::])
                
            else:
                data = x[i-num_side:i+num_side+1]
                # locate peak in data
                data_lshift = x[i-num_side-1:i+num_side]
                data_rshift = x[i-num_side+1:i+num_side+2]
                indd = np.logical_and(data>data_rshift, data>data_lshift)
                indd1 = np.where(indd>0)[0]
                noise_left  = np.mean(x[i-num_side:i-num_guard_half])
                noise_right = np.mean(x[i+num_guard_half+1:i+num_side+1])
            
            # check conditions whether to continue or move to next loop iteration
            if(i-num_side < 0):
                if ((np.sum(indd) == 0) or (i not in indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
                    continue
            else:
                if ((np.sum(indd) == 0) or (i not in i-num_side+indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
                    continue
                
            
            p_noise     = np.minimum(noise_left, noise_right) # noise power is minimum of two sides
            
            threshold = alpha * p_noise # choose the threshold to achieve PFA
            
            if x[i] > threshold: 
                peak_idx.append(i) # store index corresponding to x
                
    
    peak_idx = np.array(peak_idx, dtype=int)
    
    return peak_idx

def CFAR_SO_2D_suboptimal(x, num_train, num_guard, rate_fa, mode2D):
    '''
    Comments :  This is a sub-optimal implementation of CFAR2D, where 2 CFAR1D are run for every row and every column
    and only those peaks which exists in both row wise CFARs and column wise CFARs survives. This is not a full-fledged
    2D CFAR since diagonal and antidiagonal elements are not a part of window for CUT (cell under test)
    Inputs [1] x : input signal matrix (MxN)
           [2] num_train: number of cells from where noise power is estimated (include both sides around cell under test)
           [3] num_gaurd: number of gaurd bands around cell under test (include both sides around cell under test)
           [4] rate_fa: Target false alarm probability
           [5] mode2D : 2 length binary vector where 1st entry correspond to mode for RowDimension and 2nd entry corresponds to mode for ColumnDimension
           
    Outputs [1] peak_idx (locations of peaks in input signal) as np.array (2D array)
    '''
    
    
    M, N = x.shape #M: number of rows, N: number of columns
    peak_idx_rows = []
    peak_idx_cols = []
    cnt1 = 0
    cnt2 = 0
    for i in range(0,M): # for every row
        idx = CFAR_SO_1D(x=x[i,:], num_train=num_train, num_guard=num_guard, rate_fa=rate_fa, mode=mode2D[0])
        tmp = np.array(np.meshgrid(i,idx)).T.reshape(-1,2)
        peak_idx_rows.append(tmp)
        cnt1 += tmp.shape[0]
     
    for i in range(0,N): # for every column
        idx = CFAR_SO_1D(x=x[:,i], num_train=num_train, num_guard=num_guard, rate_fa=rate_fa, mode=mode2D[1])
        tmp = np.array(np.meshgrid(idx,i)).T.reshape(-1,2)
        peak_idx_cols.append(tmp)
        cnt2 += tmp.shape[0]
        
    arr1 = np.zeros((cnt1,2), dtype=np.int)
    arr2 = np.zeros((cnt2,2), dtype=np.int)
    cnt3 = 0
    cnt4 = 0
    for i in range(len(peak_idx_rows)):
        data = peak_idx_rows[i] #2D array
        arr1[cnt3:cnt3+data.shape[0],:] = data
        cnt3 = cnt3+data.shape[0]
        
    for i in range(len(peak_idx_cols)):
        data = peak_idx_cols[i] #2D array
        arr2[cnt4:cnt4+data.shape[0],:] = data
        cnt4 = cnt4+data.shape[0]
    
    # find common peaks (which exist both in peak_idx_rows and peak_idx_cols)
    aset = set([tuple(x) for x in arr1])
    bset = set([tuple(x) for x in arr2])
    peak_idx = np.array([x for x in aset & bset], dtype=int)
        
    return peak_idx

#def CFAR_GO_1D(x, num_train, num_guard, rate_fa):
#    '''
#    Inputs [1] x : input signal vector
#           [2] num_train: number of cells from where noise power is estimated (include both sides around cell under test)
#           [3] num_gaurd: number of gaurd bands around cell under test (include both sides around cell under test)
#           [4] rate_fa: Target false alarm probability
#           
#    Outputs [1] peak_idx (locations of peaks in input signal) as np.array
#    '''
#    
#    num_cells = x.size
#    num_train_half = round(num_train / 2)
#    num_guard_half = round(num_guard / 2)
#    num_side = num_train_half + num_guard_half # one-side
# 
#    alpha = num_train*(rate_fa**(-1/num_train) - 1) # threshold factor
#    
#    peak_idx = []
#    for i in range(num_side+1, num_cells - num_side -1):
#        #find all local peaks in current window around CUT (cell under test)
#        data        = x[i-num_side:i+num_side+1]
#        data_rshift = x[i-num_side+1:i+num_side+2]
#        data_lshift = x[i-num_side-1:i+num_side]
#        indd = np.logical_and(data>data_rshift, data>data_lshift)
#        indd1 = np.where(indd>0)[0]
#        
#        if ((np.sum(indd) == 0) or (i not in i-num_side+indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
#            continue
#        
##        if i != i-num_side+np.argmax(x[i-num_side:i+num_side+1]): # if it not a peak in current search range, continue
##            continue
#        
#        noise_left  = np.sum(x[i-num_side:i-num_guard_half])
#        noise_right = np.sum(x[i+num_guard_half+1:i+num_side+1])
#        p_noise     = np.maximum(noise_left, noise_right)/num_train_half # noise power is maximum of two sides
#        
#        threshold = alpha * p_noise # choose the threshold to achieve PFA
#        
#        if x[i] > threshold: 
#            peak_idx.append(i)
#    
#    peak_idx = np.array(peak_idx, dtype=int)
#    
#    return peak_idx
    
def CFAR_GO_1D(x, num_train, num_guard, rate_fa, mode):
    '''
    Inputs [1] x : input signal vector
           [2] num_train: number of cells from where noise power is estimated (include both sides around cell under test)
           [3] num_gaurd: number of gaurd bands around cell under test (include both sides around cell under test)
           [4] rate_fa: Target false alarm probability
           [5] mode: if 0, then data is assumed to be cyclic else data is not cyclic
           
    Outputs [1] peak_idx (locations of peaks in input signal) as np.array
    '''
    
    num_cells = x.size
    num_train_half = round(num_train / 2)
    num_guard_half = round(num_guard / 2)
    num_side = num_train_half + num_guard_half # one-side
 
    alpha = num_train*(rate_fa**(-1/num_train) - 1) # threshold factor
    peak_idx = []
    
    if mode==0:
        # since FFT is periodic, construct train+gaurd around edges
        x_start = x[0:num_side+1]
        x_end   = x[num_cells-num_side-1::]
        x_new   = np.hstack((x_end, x, x_start))
        num_cells_new = x_new.size       
        
        for i in range(num_side+1, num_cells_new - num_side -2): # scan in x_new
            #find all local peaks in current window around CUT (cell under test)            
            data = x_new[i-num_side:i+num_side+1]
            data_rshift = x_new[i-num_side+1:i+num_side+2]
            data_lshift = x_new[i-num_side-1:i+num_side]
            indd = np.logical_and(data>data_rshift, data>data_lshift)
            indd1 = np.where(indd>0)[0]
            
            if ((np.sum(indd) == 0) or (i not in i-num_side+indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
                continue
            
    #        if i != i-num_side+np.argmax(x[i-num_side:i+num_side+1]): # if it not a peak in current search range, continue
    #            continue
            
            noise_left  = np.mean(x_new[i-num_side:i-num_guard_half])
            noise_right = np.mean(x_new[i+num_guard_half+1:i+num_side+1])
            p_noise     = np.maximum(noise_left, noise_right) # noise power is minimum of two sides
            
            threshold = alpha * p_noise # choose the threshold to achieve PFA
            
            if x_new[i] > threshold: 
                peak_idx.append(i-num_side-1) # store index corresponding to x
                
    else: # input data is not periodic
        for i in range(0, num_cells): # scan in x
#            print(i)
#            if(i==4):
#                print('Here')
            if(i-num_side <= 0): #complete data is not there on left side
                data = x[0:i+num_side+1]
                # locate peak in data
                #data_rshift = x[i+1:i+num_side+2]
#                if(i==0): # index0 has no data on left
#                    data_lshift = np.hstack((0,x[0:i+num_side])) # add 0 sample on left
#                else:
#                    data_lshift = x[i-1:i+num_side]
                data_rshift = x[1:i+num_side+2]
                data_lshift = np.hstack((0,x[0:i+num_side])) # add 0 sample on left
                indd = np.logical_and(data>data_rshift, data>data_lshift)
                indd1 = np.where(indd>0)[0]
                
                if(i<=num_guard_half): # there is no sample to estimate noise on left side
                    noise_left = 0
                else:
                    noise_left = np.mean(x[0:i-num_guard_half])
                
                noise_right = np.mean(x[i+num_guard_half+1:i+num_side+1])
                
            elif(i+num_side >= num_cells-1): # complete data is not there on right side
                data = x[i-num_side::]
                # locate peak in data
                data_lshift = x[i-num_side-1:-1]
#                if(i==num_cells-1): # there is no sample to right of last cell
#                    data_rshift = np.hstack((x[i-num_side+1::],0)) # add 0 sample on right
#                else:
#                    data_rshift = x[i-num_side+1:i-num_side+2]
                data_rshift = np.hstack((x[i-num_side+1::],0))
                indd = np.logical_and(data>data_rshift, data>data_lshift)
                indd1 = np.where(indd>0)[0]
                
                noise_left  = np.mean(x[i-num_side:i-num_guard_half])
                if(i+num_guard_half >= (num_cells-1)): # there are no noise cells to right
                    noise_right = 0
                else:
                    noise_right = np.mean(x[i+num_guard_half+1::])
                
            else:
                data = x[i-num_side:i+num_side+1]
                # locate peak in data
                data_lshift = x[i-num_side-1:i+num_side]
                data_rshift = x[i-num_side+1:i+num_side+2]
                indd = np.logical_and(data>data_rshift, data>data_lshift)
                indd1 = np.where(indd>0)[0]
                noise_left  = np.mean(x[i-num_side:i-num_guard_half])
                noise_right = np.mean(x[i+num_guard_half+1:i+num_side+1])
            
            # check conditions whether to continue or move to next loop iteration
            if(i-num_side < 0):
                if ((np.sum(indd) == 0) or (i not in indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
                    continue
            else:
                if ((np.sum(indd) == 0) or (i not in i-num_side+indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
                    continue
                
            
            p_noise     = np.maximum(noise_left, noise_right) # noise power is minimum of two sides
            
            threshold = alpha * p_noise # choose the threshold to achieve PFA
            
            if x[i] > threshold: 
                peak_idx.append(i) # store index corresponding to x
                
    
    peak_idx = np.array(peak_idx, dtype=int)
    
    return peak_idx

def CFAR_GO_2D_suboptimal(x, num_train, num_guard, rate_fa, mode2D):
    '''
    Comments :  This is a sub-optimal implementation of CFAR2D, where 2 CFAR1D are run for every row and every column
    and only those peaks which exists in both row wise CFARs and column wise CFARs survives. This is not a full-fledged
    2D CFAR since diagonal and antidiagonal elements are not a part of window for CUT (cell under test)
    Inputs [1] x : input signal matrix (MxN)
           [2] num_train: number of cells from where noise power is estimated (include both sides around cell under test)
           [3] num_gaurd: number of gaurd bands around cell under test (include both sides around cell under test)
           [4] rate_fa: Target false alarm probability
           [5] mode: if 0, then data is assumed to be cyclic else data is not cyclic
           
    Outputs [1] peak_idx (locations of peaks in input signal) as np.array (2D array)
    '''
    
    
    M, N = x.shape #M: number of rows, N: number of columns
    peak_idx_rows = []
    peak_idx_cols = []
    cnt1 = 0
    cnt2 = 0
    for i in range(0,M): # for every row
        idx = CFAR_GO_1D(x=x[i,:], num_train=num_train, num_guard=num_guard, rate_fa=rate_fa, mode=mode2D[0])
        tmp = np.array(np.meshgrid(i,idx)).T.reshape(-1,2)
        peak_idx_rows.append(tmp)
        cnt1 += tmp.shape[0]
     
    for i in range(0,N): # for every column
        idx = CFAR_GO_1D(x=x[:,i], num_train=num_train, num_guard=num_guard, rate_fa=rate_fa, mode=mode2D[1])
        tmp = np.array(np.meshgrid(idx,i)).T.reshape(-1,2)
        peak_idx_cols.append(tmp)
        cnt2 += tmp.shape[0]
        
    arr1 = np.zeros((cnt1,2), dtype=np.int)
    arr2 = np.zeros((cnt2,2), dtype=np.int)
    cnt3 = 0
    cnt4 = 0
    for i in range(len(peak_idx_rows)):
        data = peak_idx_rows[i] #2D array
        arr1[cnt3:cnt3+data.shape[0],:] = data
        cnt3 = cnt3+data.shape[0]
        
    for i in range(len(peak_idx_cols)):
        data = peak_idx_cols[i] #2D array
        arr2[cnt4:cnt4+data.shape[0],:] = data
        cnt4 = cnt4+data.shape[0]
    
    # find common peaks (which exist both in peak_idx_rows and peak_idx_cols)
    aset = set([tuple(x) for x in arr1])
    bset = set([tuple(x) for x in arr2])
    peak_idx = np.array([x for x in aset & bset], dtype=int)
        
    return peak_idx

#def CFAR_OS_1D(x, num_train, num_guard, rate_fa, OrderStatisticIndx):
#    '''
#    Inputs [1] x : input signal vector
#           [2] num_train: number of cells from where noise power is estimated (include both sides around cell under test)
#           [3] num_gaurd: number of gaurd bands around cell under test (include both sides around cell under test)
#           [4] rate_fa: Target false alarm probability
#           [5] OrderStatisticIndx=k : Kth largest noise sample is chosen to calculate noise power
#           
#    Outputs [1] peak_idx (locations of peaks in input signal) as np.array
#    '''
#    
#    num_cells = x.size
#    num_train_half = round(num_train / 2)
#    num_guard_half = round(num_guard / 2)
#    num_side = num_train_half + num_guard_half # one-side
# 
#    alpha = num_train*(rate_fa**(-1/num_train) - 1) # threshold factor
#    # PFA = K*(num_train_choose_K)*fact(k-1)*fact(alpha+num_train-K)/fact(alpha+num_train)
#    # now using the above formula, choose the apha for given PFA
#    # alpha = 688# threshold factor
#    
#    peak_idx = []
#    for i in range(num_side+1, num_cells - num_side - 1):
#        
#
#        #find all local peaks in current window around CUT (cell under test)
#        data        = x[i-num_side:i+num_side+1]
#        data_rshift = x[i-num_side+1:i+num_side+2]
#        data_lshift = x[i-num_side-1:i+num_side]
#        indd = np.logical_and(data>data_rshift, data>data_lshift)
#        indd1 = np.where(indd>0)[0]
#        
#        if ((np.sum(indd) == 0) or (i not in i-num_side+indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
#            continue
#        
##        if i != i-num_side+np.argmax(x[i-num_side:i+num_side+1]): # if it not a peak in current search range, continue
##            continue
#        
#        noise_left    = x[i-num_side:i-num_guard_half]
#        noise_right   = x[i+num_guard_half+1:i+num_side+1]
#        noise         = np.hstack((noise_left, noise_right))
#        noise_sorted  = -1*np.sort(-1*noise) # sort in descending order
#        noise_k       = noise_sorted[OrderStatisticIndx-1]
#        p_noise       = noise_k # noise power is kth order of sorted (descending) noise power
#        
#        threshold = alpha * p_noise # choose the threshold to achieve PFA
#        
#        if x[i] > threshold: 
#            peak_idx.append(i)
#    
#    peak_idx = np.array(peak_idx, dtype=int)
#    
#    return peak_idx
    
def CFAR_OS_1D(x, num_train, num_guard, rate_fa, OrderStatisticIndx, mode):
    '''
    Inputs [1] x : input signal vector
           [2] num_train: number of cells from where noise power is estimated (include both sides around cell under test)
           [3] num_gaurd: number of gaurd bands around cell under test (include both sides around cell under test)
           [4] rate_fa: Target false alarm probability
           [5] OrderStatisticIndx=k : Kth largest noise sample is chosen to calculate noise power
           [6] mode: if 0, then data is assumed to be cyclic else data is not cyclic
           
    Outputs [1] peak_idx (locations of peaks in input signal) as np.array
    '''
    
    num_cells = x.size
    num_train_half = round(num_train / 2)
    num_guard_half = round(num_guard / 2)
    num_side = num_train_half + num_guard_half # one-side
 
    alpha = num_train*(rate_fa**(-1/num_train) - 1) # threshold factor
    peak_idx = []
    
    if mode==0:
        # since FFT is periodic, construct train+gaurd around edges
        x_start = x[0:num_side+1]
        x_end   = x[num_cells-num_side-1::]
        x_new   = np.hstack((x_end, x, x_start))
        num_cells_new = x_new.size       
        
        for i in range(num_side+1, num_cells_new - num_side -2): # scan in x_new
            #find all local peaks in current window around CUT (cell under test)            
            data = x_new[i-num_side:i+num_side+1]
            data_rshift = x_new[i-num_side+1:i+num_side+2]
            data_lshift = x_new[i-num_side-1:i+num_side]
            indd = np.logical_and(data>data_rshift, data>data_lshift)
            indd1 = np.where(indd>0)[0]
            
            if ((np.sum(indd) == 0) or (i not in i-num_side+indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
                continue
            
    #        if i != i-num_side+np.argmax(x[i-num_side:i+num_side+1]): # if it not a peak in current search range, continue
    #            continue
            
            noise_left_samples  = x_new[i-num_side:i-num_guard_half]
            noise_right_samples = x_new[i+num_guard_half+1:i+num_side+1]
            noise = np.hstack((noise_left_samples, noise_right_samples))
            noise_sorted  = -1*np.sort(-1*noise) # sort in descending order
            noise_k       = noise_sorted[OrderStatisticIndx-1]
            p_noise       = noise_k # noise power is kth order of sorted (descending) noise power
                        
            threshold = alpha * p_noise # choose the threshold to achieve PFA
            
            if x_new[i] > threshold: 
                peak_idx.append(i-num_side-1) # store index corresponding to x
                
    else: # input data is not periodic
        for i in range(0, num_cells): # scan in x
#            print(i)
#            if(i==4):
#                print('Here')
            if(i-num_side <= 0): #complete data is not there on left side
                data = x[0:i+num_side+1]
                # locate peak in data
                #data_rshift = x[i+1:i+num_side+2]
#                if(i==0): # index0 has no data on left
#                    data_lshift = np.hstack((0,x[0:i+num_side])) # add 0 sample on left
#                else:
#                    data_lshift = x[i-1:i+num_side]
                data_rshift = x[1:i+num_side+2]
                data_lshift = np.hstack((0,x[0:i+num_side])) # add 0 sample on left
                indd = np.logical_and(data>data_rshift, data>data_lshift)
                indd1 = np.where(indd>0)[0]
                
                if(i<=num_guard_half): # there is no sample to estimate noise on left side
                    noise_left_samples = 0
                else:
                    noise_left_samples = x[0:i-num_guard_half]
                
                noise_right_samples = x[i+num_guard_half+1:i+num_side+1]
                
            elif(i+num_side >= num_cells-1): # complete data is not there on right side
                data = x[i-num_side::]
                # locate peak in data
                data_lshift = x[i-num_side-1:-1]
#                if(i==num_cells-1): # there is no sample to right of last cell
#                    data_rshift = np.hstack((x[i-num_side+1::],0)) # add 0 sample on right
#                else:
#                    data_rshift = x[i-num_side+1:i-num_side+2]
                data_rshift = np.hstack((x[i-num_side+1::],0))
                indd = np.logical_and(data>data_rshift, data>data_lshift)
                indd1 = np.where(indd>0)[0]
                
                noise_left_samples  = x[i-num_side:i-num_guard_half]
                if(i+num_guard_half >= (num_cells-1)): # there are no noise cells to right
                    noise_right_samples = 0
                else:
                    noise_right_samples = x[i+num_guard_half+1::]
                
            else:
                data = x[i-num_side:i+num_side+1]
                # locate peak in data
                data_lshift = x[i-num_side-1:i+num_side]
                data_rshift = x[i-num_side+1:i+num_side+2]
                indd = np.logical_and(data>data_rshift, data>data_lshift)
                indd1 = np.where(indd>0)[0]
                noise_left_samples  = x[i-num_side:i-num_guard_half]
                noise_right_samples = x[i+num_guard_half+1:i+num_side+1]
            
            # check conditions whether to continue or move to next loop iteration
            if(i-num_side < 0):
                if ((np.sum(indd) == 0) or (i not in indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
                    continue
            else:
                if ((np.sum(indd) == 0) or (i not in i-num_side+indd1)): # move to next loop iteration if there is no local peak found or if the CUT is not in the local peak set
                    continue
                
            
            noise         = np.hstack((noise_left_samples, noise_right_samples)) # noise power is minimum of two sides
            noise_sorted  = -1*np.sort(-1*noise) # sort in descending order
            noise_k       = noise_sorted[OrderStatisticIndx-1]
            p_noise       = noise_k # noise power is kth order of sorted (descending) noise power
            
            threshold = alpha * p_noise # choose the threshold to achieve PFA
            
            if x[i] > threshold: 
                peak_idx.append(i) # store index corresponding to x
                
    
    peak_idx = np.array(peak_idx, dtype=int)
    
    return peak_idx

def CFAR_OS_2D_suboptimal(x, num_train_x, num_guard_x, num_train_y, num_guard_y, rate_fa_x, rate_fa_y, OrderStatisticIndx_x, OrderStatisticIndx_y, mode2D):
    '''
    Comments :  This is a sub-optimal implementation of CFAR2D, where 2 CFAR1D are run for every row and every column
    and only those peaks which exists in both row wise CFARs and column wise CFARs survives. This is not a full-fledged
    2D CFAR since diagonal and antidiagonal elements are not a part of window for CUT (cell under test)
    Inputs [1] x : input signal matrix (MxN)
           [2] num_train: number of cells from where noise power is estimated (include both sides around cell under test)
           [3] num_gaurd: number of gaurd bands around cell under test (include both sides around cell under test)
           [4] rate_fa: Target false alarm probability
           [5] OrderStatisticIndx=k : Kth largest noise sample is chosen to calculate noise power
           [6] mode: if 0, then data is assumed to be cyclic else data is not cyclic
           
           
    Outputs [1] peak_idx (locations of peaks in input signal) as np.array (2D array)
    '''
    
    
    M, N = x.shape #M: number of rows, N: number of columns
    peak_idx_rows = []
    peak_idx_cols = []
    cnt1 = 0
    cnt2 = 0
    for i in range(0,M): # for every row
        idx = CFAR_OS_1D(x=x[i,:], num_train=num_train_x, num_guard=num_guard_x, rate_fa=rate_fa_x, OrderStatisticIndx=OrderStatisticIndx_x, mode=mode2D[0])
        tmp = np.array(np.meshgrid(i,idx)).T.reshape(-1,2)
        peak_idx_rows.append(tmp)
        cnt1 += tmp.shape[0]
     
    for i in range(0,N): # for every column
        idx = CFAR_OS_1D(x=x[:,i], num_train=num_train_y, num_guard=num_guard_y, rate_fa=rate_fa_y, OrderStatisticIndx=OrderStatisticIndx_y, mode=mode2D[0])
        tmp = np.array(np.meshgrid(idx,i)).T.reshape(-1,2)
        peak_idx_cols.append(tmp)
        cnt2 += tmp.shape[0]
        
    arr1 = np.zeros((cnt1,2), dtype=np.int)
    arr2 = np.zeros((cnt2,2), dtype=np.int)
    cnt3 = 0
    cnt4 = 0
    for i in range(len(peak_idx_rows)):
        data = peak_idx_rows[i] #2D array
        arr1[cnt3:cnt3+data.shape[0],:] = data
        cnt3 = cnt3+data.shape[0]
        
    for i in range(len(peak_idx_cols)):
        data = peak_idx_cols[i] #2D array
        arr2[cnt4:cnt4+data.shape[0],:] = data
        cnt4 = cnt4+data.shape[0]
    
    # find common peaks (which exist both in peak_idx_rows and peak_idx_cols)
    aset = set([tuple(x) for x in arr1])
    bset = set([tuple(x) for x in arr2])
    peak_idx = np.array([x for x in aset & bset], dtype=int)
        
    return peak_idx

SNRdB = 20 #dB
Nfft = 2**12

if 0:
    t = np.arange(0,Nfft)
    f = 0.2#0.001#0.2
    sig  = np.sin(2*np.pi*f*t)
    noise = 10**(-SNRdB/20)*np.random.randn(t.shape[0])
    sig_noise = sig + noise
    sig_noise_fft_abs = np.abs(np.fft.fft(sig_noise, n=Nfft))**2
    
    # run CFAR_CA_1D
    #peak_idx = CFAR_CA_1D(x = sig_noise_fft_abs, num_train=10, num_guard=2, rate_fa=1e-6, mode=1)
    #peak_idx = CFAR_SO_1D(x = sig_noise_fft_abs, num_train=10, num_guard=2, rate_fa=1e-6, mode=1)
    #peak_idx = CFAR_GO_1D(x = sig_noise_fft_abs, num_train=10, num_guard=2, rate_fa=1e-6, mode=1)
    peak_idx = CFAR_OS_1D(x = sig_noise_fft_abs, num_train=8, num_guard=2, rate_fa=1e-6, OrderStatisticIndx=3, mode=0)
    
    plt.figure(1)
    plt.plot(t, sig_noise, color='b', linewidth=2)
    #plt.plot(t[peak_idx], sig_noise[peak_idx], 'rD')
    plt.grid(True)
    plt.xlabel('samples')
    plt.ylabel('Amplitude')
    
    freq = np.arange(0,Nfft)*1/Nfft
    plt.figure(2)
    plt.plot(np.arange(0,Nfft)*1/Nfft, 20*np.log10(sig_noise_fft_abs), color='b', linewidth=2)
    plt.plot(freq[peak_idx], 20*np.log10(sig_noise_fft_abs[peak_idx]), 'rD')
    plt.grid(True)
    plt.xlabel('Freq')
    plt.ylabel('dB')
    

if 0:
    #sig2D = np.zeros((512,1024))
    sig2D = np.zeros((128,256))
    # just add noise to the signal
    sig2D += 10**(-SNRdB/20)*np.random.randn(128,256)
    cols = np.random.randint(low=0, high=255, size=2) # 1 random integer
    rows = np.random.randint(low=0, high=127, size=2) # 1 random integer
    sig2D[rows, cols] = 1
    
    #sig2D[1::,1::] = 0
    #peak_idx = CFAR_SO_2D_suboptimal(x=sig2D**2, num_train=10, num_guard=2, rate_fa=1e-7, mode2D=[1,0])
    #peak_idx = CFAR_CA_2D_suboptimal(x=sig2D**2, num_train=10, num_guard=2, rate_fa=1e-7, mode2D=[1,0])
    #peak_idx = CFAR_GO_2D_suboptimal(x=sig2D**2, num_train=10, num_guard=2, rate_fa=1e-7, mode2D=[1,1])
    peak_idx = CFAR_OS_2D_suboptimal(x=np.abs(sig2D)**2, num_train=10, num_guard=2, rate_fa=1e-7, OrderStatisticIndx=3, mode2D=[1,1])
    
    plt.figure(1)
    plt.imshow(20*np.log10(np.abs(sig2D)), aspect='auto')
    plt.scatter(peak_idx[:,1], peak_idx[:,0], color='r')


#    # only for debug
#    x = np.arange(0,256)
#    y = np.arange(0,128)
#    X,Y = np.meshgrid(x,y)
#    fig = plt.figure(100)
#    ax = fig.gca(projection='3d')
#    surf = ax.plot_surface(X, Y, 10*np.log10((sig2D**2)), rstride=1, cstride=1, antialiased=True)
#    #Show the plot
#    plt.show()
    
## debug
#xx = np.array([0.10936143, 0.10877028, 0.10703843, 0.10420355, 0.10032736,
#       0.09549418, 0.08980906, 0.08339553, 0.07639322, 0.06895533,
#       0.06124657, 0.05344202, 0.04572777, 0.03830541, 0.03140324,
#       0.02529875, 0.02034967, 0.01698502, 0.01550427, 0.0156959 ,
#       0.01686357, 0.01831359, 0.01960734, 0.02052578, 0.0209862 ,
#       0.0209878 , 0.02058221, 0.01985709, 0.01892542, 0.0179156 ,
#       0.01695858, 0.01616927, 0.01562318, 0.01533658, 0.01526237,
#       0.01530648, 0.01535555, 0.01530231, 0.0150615 , 0.01457718,
#       0.01382538, 0.0128156 , 0.01159407, 0.01025191, 0.00894127,
#       0.00789433, 0.00739996, 0.00765261, 0.00857648, 0.0099027 ,
#       0.01136143, 0.01275339, 0.0139407 , 0.01482763, 0.01534835,
#       0.01546056, 0.01514218, 0.01438947, 0.01321565, 0.01164955,
#       0.00973415, 0.00752502, 0.00508899, 0.00250758, 0.00044372,
#       0.00289877, 0.00547376, 0.00789457, 0.01008221, 0.01197057,
#       0.01350473, 0.01464238, 0.01535546, 0.01563163, 0.0154756 ,
#       0.01491056, 0.01398019, 0.01275219, 0.01132513, 0.00984185,
#       0.00851017, 0.00761134, 0.00741731, 0.00798522, 0.00909767,
#       0.01045817, 0.01183632, 0.01308308, 0.01410958, 0.01487098,
#       0.01535857, 0.01559661, 0.01564101, 0.01557679, 0.01551105,
#       0.01555758, 0.01581205, 0.01632434, 0.0170814 , 0.01801019,
#       0.01899709, 0.01991138, 0.02062436, 0.0210228 , 0.02101908,
#       0.0205623 , 0.01965487, 0.01838231, 0.01696737, 0.01585041,
#       0.01571675, 0.01724189, 0.02062596, 0.02557701, 0.03167588,
#       0.03856954, 0.04598194, 0.05368488, 0.06147656, 0.06917061,
#       0.07659177, 0.08357523, 0.08996779, 0.09562995, 0.10043835,
#       0.10428822, 0.10709557, 0.10879907])
#    
##peak_idx = CFAR_OS_1D(x = xx**2, num_train=8, num_guard=16, rate_fa=1e-3, OrderStatisticIndx=4, mode=0)
#peak_idx = CFAR_CA_1D(x = xx**2, num_train=16, num_guard=32, rate_fa=1e-3, mode=0)

