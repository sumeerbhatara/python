# -*- coding: utf-8 -*-
"""
 Copyright Steradian Semiconductors Private Limited.
 All rights reserved. DO NOT REDISTRIBUTE.

 THIS SOFTWARE IS PROVIDED BY STERADIAN SEMICONDUCTORS PRIVATE LIMITED AND
 CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT
 NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
 A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL STERADIAN
 SEMICONDUCTORS PRIVATE LIMITED AND CONTRIBUTORS BE LIABLE FOR ANY
 DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
 ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF
 THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

Created on Sun Dec  6 21:23:27 2020
"""


from __future__ import division
# %matplotlib qt
import scipy.signal as sps
#from deltasigma import *
import numpy as np
import matplotlib.pyplot as plt
#import sts_amr_ctdsm as amr
import scipy as sp
from statistics import stdev
plt.rcParams.update({'font.size': 14})
plt.rcParams.update({
    "text.usetex": False,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": 'cm'})

plt.style.use('ggplot')
#%%
def calsnr(Pd,N):
    finbin=32
    spow=np.sum(Pd[27:37]) #N=8192
    npow=np.sum(Pd[5:int(N/108)])-spow #N=256
    hpow=np.sum(Pd[2*finbin-6:2*finbin+6])+0*np.sum(Pd[3*finbin-6:3*finbin+6])
    spur_pow=np.sum(Pd[54:62]) #N=128
    SNR=10*np.log10(spow/(npow-hpow-0*spur_pow))
    SNDR=10*np.log10(spow/npow)
    return SNR,SNDR

#%%
#data=np.loadtxt('G:\\My Drive\\SVR4414_2P0\\data\\dsm_data_1_1_msa.txt',delimiter=',',skiprows=0, dtype=np.int16)

fig, axs = plt.subplots(2, 1, num=1)
fig.set_size_inches(12, 8)

files = ['data2bit_RAA_28_07_2022_1ramps_allch_run2.npy', 'data2bit_3p0_28_07_2022_4ramps_allch.npy']

numFiles = len(files)

for k in np.arange(numFiles):

    aa = np.load(files[k])
    data2 = np.frombuffer(aa, dtype='int16')
    data = data2[0:0+2046]
    x=0
    dx=np.zeros(len(data)*16//2+x); er=np.zeros(len(data)*16//2+x)
    di=np.zeros(len(data)*16//4+x); dq=np.zeros(len(data)*16//4+x)
    eri=np.zeros(len(data)*16//4+x); erq=np.zeros(len(data)*16//4+x)


    k=0;    l=0
    for i in np.arange(0,len(data),3):
        bindata_strr1=np.binary_repr(data[i],16)
        bindata_strr2=np.binary_repr(data[i+1],16)
        bindata_strr3=np.binary_repr(data[i+2],16)
        bindata_strr = bindata_strr3 + bindata_strr2 + bindata_strr1

        #bindata_strr = bindata_strr[::-1]
        k=0
        for j in np.arange(0,48,2):
            if bindata_strr[j:j+2]=='00':
                dx[k]=-1;   er[k]=0;    k=k+1
            elif bindata_strr[j:j+2]=='11':
                dx[k]=1;   er[k]=0;     k=k+1
            elif bindata_strr[j:j+2]=='10':
                dx[k]=0;   er[k]=1;     k=k+1
            elif bindata_strr[j:j+2]=='01':
                dx[k]=0;   er[k]=0;     k=k+1

        dq[l:l+12]=dx[:12]
        di[l:l+12]=dx[12:24]
        erq[l:l+12]=er[:12]
        eri[l:l+12]=er[12:24]
        l=l+12

    di = di - np.average(di)
    dq = dq - np.average(dq)

    fs=5.4e9;  N=8192

    # r=np.arange(2000,len(di)-N,250)
    # alp=np.arange(0,1,1)
    # Pdimax=0;   SNR_qmin=100;   Pdimin=0;   SNR_avg=0
    # SNR_imax=0; SNR_qmax=0; SNR_cmax=0; xx=0
    # for q in alp:
    #     for Nbeg in r:
    #         dq=di
    #         Pdq=np.square(np.abs(np.fft.fft(sps.blackmanharris(N+1)[:-1]*dq[Nbeg:Nbeg+N],N)))

    #         SNR_q,SNDR_q=calsnr(Pdq,N)
    #         SNR_avg=(SNR_avg+SNR_q)
    #         xx=xx+1
    #         print(SNR_q)
    #         # print(SNDR_q)

    #         if SNR_q>SNR_qmax:
    #             SNR_qmax=SNR_q
    #         if SNR_q<SNR_qmin:
    #             SNR_qmin=SNR_q

    #     print("SNDRmax/SNDRmin/SNDR_avg=%1.2f %1.2f %1.2f"%(SNR_qmax,SNR_qmin,SNR_avg/xx))

    #%%
    N=8184; Nbeg=500; fs=5.3166e9

    [f,Pdifull]=sps.welch(di[:int(2*N)],fs,window=sps.windows.blackmanharris(N+1)[:-1],noverlap=int(N-1),nfft=N)
    Pdifull=Pdifull*fs/2/N

    N = len(di)

    win = np.hanning(N)

    di_fft = np.fft.fft((di * win)/np.sum(win))
    dq_fft = np.fft.fft((dq * win)/np.sum(win))

    # plt.semilogx(f[:N//2]/1e6,10*np.log10(Pdifull[:N//2])+10)
    # plt.axvline(x=fs//108/1e6,color='r')
    # plt.grid(1)

    f = (np.arange(0,len(di)) - len(di)/2) * (fs/len(di))/1e6

    axs[0].semilogx(f, 20*np.log10(np.abs(np.fft.fftshift(di_fft))))
    axs[0].set_xlabel('Frequency (MHz)')
    axs[1].semilogx(f, 20*np.log10(np.abs(np.fft.fftshift(dq_fft))))
    axs[1].set_xlabel('Frequency (MHz)')
    axs[0].grid(True)
    axs[1].grid(True)
    axs[0].set_title('I channel', fontsize=14)
    axs[1].set_title('Q channel', fontsize=14)

fig.tight_layout()