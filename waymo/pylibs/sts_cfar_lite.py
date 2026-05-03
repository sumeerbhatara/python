# -*- coding: utf-8 -*-
"""
Created on Sat Aug 24 09:38:19 2019

@author: User
"""

import sys
sys.path.append("..")

import numpy as np
import matplotlib.pyplot as plt
from skimage.morphology import extrema

class cfarlite:

    def __init__(self,Nrow,Ncol,Nskiprow,Nskipcol,Nneigrow,Nneigcol):
                
        self.Nsize= Ncol*Nrow        
        Ncav= 2*(Nneigcol+Nneigrow)        
        coloverhang= Nskipcol+Nneigcol
        self.rowoverhang= Nskiprow+Nneigrow
        
        self.ncolcount= 2*Nneigcol
        self.nrowcount= 2*Nneigrow+1
        
        self.validindexstart= Ncol*self.rowoverhang

        self.dsize= (Nrow+2*self.rowoverhang,Ncol)
        self.dataimage= np.zeros(self.dsize,dtype='float32')
        
        count=0
        self.neighindx_1d= np.zeros((self.Nsize,Ncav),dtype='int')
        
        self.rinx= np.arange(self.Nsize)
        
        for i in range(Nrow):
            for j in range(Ncol):
                inxL= np.arange((j-Nskipcol-Nneigcol),j-Nskipcol,1)
                inxR= np.arange((j+Nskipcol+1),j+Nskipcol+Nneigcol+1,1)
                inxL[inxL<0]= inxL[inxL<0]+Ncol
                inxR[inxR>=Ncol]= inxR[inxR>=Ncol]-Ncol
                
                inxLR= np.append(inxL,inxR)        
                colindex= np.vstack((inxLR*0+i+self.rowoverhang,inxLR))
        
                inyB= np.arange((i-Nskiprow-Nneigrow),i-Nskiprow,1)+self.rowoverhang
                inyT= np.arange((i+Nskiprow+1),i+Nskiprow+Nneigrow+1,1)+self.rowoverhang
        
                inyBT= np.append(inyB,inyT)        
                rowindex= np.vstack((inyBT,inyBT*0+j))
                
                neighindx= np.hstack((colindex,rowindex))
                
                self.neighindx_1d[count,:]= np.ravel_multi_index(neighindx,self.dsize)
                        
                count+=1
                                    
        return


    def verify_indexing(self,inxloc2d):
        
        inx= np.ravel_multi_index(inxloc2d,self.dsize)

        p=(np.random.random(self.dsize)+2).flatten()
        p[self.neighindx_1d[inx,:]]=0
        
        plt.matshow(np.flipud(p.reshape(self.dsize)),cmap='jet')
                
        return


    def detect_cfar_ca(self,datain,SNRlin):
        
        datacol= datain[self.neighindx_1d[:,0:self.ncolcount]]
        datarow= datain[self.neighindx_1d[:,self.ncolcount:]]
        
        N1= np.mean(datacol,axis=1)
        N2= np.mean(datarow,axis=1)
                
        N= np.minimum(N1,N2)*SNRlin
        
        inx= np.where(datain[self.validindexstart:self.validindexstart+self.Nsize]>N)[0]
        
        inxreturn= np.arange(self.validindexstart,self.validindexstart+self.Nsize,1)[inx]

        inx2d= np.unravel_index(inxreturn,self.dsize)
        
        return inx2d


    def detect_cfar_os(self,datain,SNRlin,k):
        
        dataall= datain[self.neighindx_1d]
        inx= np.argsort(dataall,axis=1)
        
        N1= dataall[self.rinx,inx[:,-k]]
                        
        N= N1*SNRlin
        
        inx= np.where(datain[self.validindexstart:self.validindexstart+self.Nsize]>N)[0]
        
        inxreturn= np.arange(self.validindexstart,self.validindexstart+self.Nsize,1)[inx]
        
        inx2d= np.unravel_index(inxreturn,self.dsize)
        
        inxR= inx2d[0]-self.rowoverhang
        inxD= inx2d[1]
                
        return inxR,inxD


    def extract_2dmax(self,inp,h):
        h_maxima = extrema.h_maxima(inp, h)
        inx= np.where(h_maxima>0)
        
        return inx


    def detect_cfar_os_on_peaks(self,datab,datae,SNRlin,k,h):

#   datab= 2d basic data
#   datae= 2d extended data
#   SNRlin= liner SNR, 10 means 10dB
#   k= kth from peak
#   h= min value - set as global noise level+6
        
        inxb2d= self.extract_2dmax(datab,h) # get peaks on base data
        inxb1d= np.ravel_multi_index(inxb2d,datab.shape) # convert the 2d index to 1d       
        inxnei= self.neighindx_1d[inxb1d,:] # filter the neighbors around valid peaks
        
        dataaef= datae.flatten()
        datanei= dataaef[inxnei]
        inx= np.argsort(datanei,axis=1)
        
        N= datanei[np.arange(datanei.shape[0]),inx[:,-k]] * SNRlin   
        
        S= datab[inxb2d]
        
        inxdet= np.where(S>N)[0]
                
        inxdet2d= np.unravel_index(inxb1d[inxdet],datab.shape)
        
        return N,S,inxdet2d
