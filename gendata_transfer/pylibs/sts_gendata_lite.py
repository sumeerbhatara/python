# -*- coding: utf-8 -*-
"""
Created on Mon Feb  4 15:18:47 2019

@author: Apu
"""

import sys
sys.path.append("..")

import numpy as np
import matplotlib.pyplot as plt
#from pylibs import sts_curves_lite
import datetime
import re
import os
import scipy.signal as scsg
import itertools as itr
from pylibs import sts_vector
from pylibs import sts_beamformer

class sts_gendata_obj:

    def __init__(self,myparams,entry_defaults):
        
        self.myparams= myparams

        self.Ntargets= np.sum(self.myparams['NtargetPerRangeList'])
        self.Nranges= self.myparams['NtargetPerRangeList'].size
        
#        bdict= self.sts_load_board_data(self.myparams)
        self.sts_show_board_sw_sequence(entry_defaults,0)

#        self.myparams['Ntx']= self.myparams['txsworder'].size
#        self.myparams['Nrx']= self.myparams['rxsworder'].size

        self.myparams['Ntx']= entry_defaults['TxSelSeq'].size
        self.myparams['Nrx']= self.LRXMA.shape[0]
        
        self.myparams['Nramps']= self.myparams['Ntx']*self.myparams['NrampsperTX']

        self.myparams['clight']= 3e8

        self.myparams['Nfft']= self.myparams['Npts']//2
        
        self.myparams['Tramp2ramp']= self.myparams['Nramp2ramp']/self.myparams['fs']

        self.myparams['Tramp']= (self.myparams['Npts']-1)/self.myparams['fs']
        self.myparams['Su']= self.myparams['BW']/self.myparams['Tramp']
        self.myparams['RRes']= self.myparams['clight']/(2*self.myparams['BW'])

        self.myparams['BWfact']= (self.myparams['Npts']-self.myparams['Nskip'])/self.myparams['Npts']
        
        self.myparams['fceff']= self.myparams['fc']+self.myparams['BW']/2 - (self.myparams['BWfact']*self.myparams['BW']/2)
        
        self.myparams['lamo']= self.myparams['clight']/self.myparams['fceff']

        self.IQMMnum= 10**(self.myparams['IQMMm']/20)
        self.IQMMrad= np.deg2rad(self.myparams['IQMMp'])

        self.t= np.arange(self.myparams['Npts'])/self.myparams['fs']
        self.fa= self.myparams['fc']-self.myparams['BW']/2

        self.rwin= np.hanning(self.myparams['Npts']-self.myparams['Nskip']).astype('float32')

        self.Raxis= np.arange(self.myparams['Nfft'])*self.myparams['RRes']  
        self.Nnonrange= self.myparams['Nramps']*self.myparams['Nrx']
        self.windop= np.hanning(self.myparams['NrampsperTX'])
        
        self.myparams['time_stamp']= re.sub(r':', '_',re.sub(r'\s+', '_',datetime.datetime.now().strftime("%c")))

        self.folder_list= ['raw_data']

        self.fpath = self.myparams['fpath']+self.myparams['time_stamp']+'\\'
        
        for fl in self.folder_list:
            if not os.path.exists(self.fpath+fl):
                os.makedirs(self.fpath+fl)

        self.dbinmps= (self.myparams['fs']/myparams['Nramp2ramp'])/self.myparams['NrampsperTX']*(self.myparams['lamo']/2)
        self.drbinmps= self.dbinmps/self.myparams['Txfft']

        self.dbinmpsnew= (self.myparams['fs']/myparams['Nramp2ramp'])/(self.myparams['NrampsperTX']*self.myparams['txdophalf'][1])*(self.myparams['lamo']/2)


        self.dTtx= myparams['Nramp2ramp']*myparams['NrampsperTX']/myparams['fs'] # tx sampling period

        self.Nfloor= -174+self.myparams['CNF']+self.myparams['GBB']+10*np.log10(self.myparams['fs']/self.myparams['Npts'])
                
        self.NoiseScaler= 10**((self.Nfloor-10)/20) * np.sqrt(self.myparams['Npts']) # noise scaling factor

        SigTarget= self.myparams['SNR']+self.Nfloor

        self.wts= 10**((SigTarget-10)/20)*1.6
                    
        return


    def sts_load_board_data(self,myparams):
        
        ########################################
        # 22/05/2019
        # 1. Added copying the components gds to release folder
        # 2. Added copying the board input file to release folder
        # 3. Added no action if the release folder exists
        ########################################
        ########################################
        # 18/07/2019
        # 1. Replacing scaling for Balun with extra 1000x
        ########################################
    
        if (myparams['pFWSelection']== 'SRIR256_1p7'):
            boardfname= '..\\curves\\board_file_STSSYS1P7_Type_A.txt'        
        elif (myparams['pFWSelection']== 'SRIR144'):
            boardfname= '..\\curves\\board_file_SRIR144_STSSYS3IC1P0_typeC.txt'
        elif (myparams['pFWSelection']== 'SRIR16'):
            print(myparams['pFWSelection'] + ' unsupported')
            return
        elif (myparams['pFWSelection']== 'SRIR16_legacy_fw35'):
            print(myparams['pFWSelection'] + ' unsupported')
            return
                    
        ##############################
        # algorithm
        ##############################
        
        bdict= sts_curves_lite.sts_load_board_control_file(boardfname) # load board description

        ant_phase_center,antphase_center_poly= sts_curves_lite.comp_antenna_phasecenter(bdict)
        sts_curves_lite.prepare_antenna_ma_data(bdict,ant_phase_center)

        g=bdict['ANloctx'][myparams['txsworder'],:]
        h=bdict['ANlocrx'][myparams['rxsworder'],:]
        
        plt.figure(19812095)
        
        for i in range(g.shape[0]):
            plt.plot(g[i,0],g[i,1],'bo')
            plt.text(g[i,0]+np.random.randn()/2,g[i,1]+np.random.randn()/2,'TX'+str(i),ha='center',color='red')

        for i in range(h.shape[0]):
            plt.plot(h[i,0],h[i,1],'bo')
            plt.text(h[i,0]+np.random.randn()/2,h[i,1]+np.random.randn()/2,'RX'+str(i),ha='center',color='cyan')
            
        plt.grid(True)
        plt.gca().set_aspect('equal', adjustable='box')

        self.LTXMA= np.zeros((g.shape[0],3))
        self.LRXMA= np.zeros((h.shape[0],3))
        
        self.LTXMA[:,np.array([0,2])]= g[:,np.array([0,1])]*1e-3
        self.LRXMA[:,np.array([0,2])]= h[:,np.array([0,1])]*1e-3
        
        return bdict


    def comp_distance_matrix_beta(self,Ltx,Lrx,Lob,c):
    
        Ntx= Ltx.shape[0]
        Nrx= Lrx.shape[0]
        
        txdm= -Ltx[None,:,:]+Lob[:,None,:]
        rxdm= -Lrx[None,:,:]+Lob[:,None,:]
            
        dtx= np.linalg.norm(txdm,axis=2)
        drx= np.linalg.norm(rxdm,axis=2)
        
        dall= (dtx[:,:,None]+drx[:,None,:])/c
                
        Td= dall.reshape(-1,Ntx*Nrx)
        
        return Td


    def define_array(self):

        if (self.myparams['arraytype']== 'simple1d'):

            self.LTXMA= np.zeros((self.myparams['Ntx'],3))
            self.LRXMA= np.zeros((self.myparams['Nrx'],3))            

            for i in range(self.myparams['Ntx']):            
                self.LTXMA[i,0]= i*self.myparams['dtx']    

            for i in range(self.myparams['Nrx']):            
                self.LRXMA[i,0]= i*self.myparams['drx']    

            self.LRXMA[:,1]= -20e-3
                
        return


    def plot_array(self):
        
        plt.figure(10981717628)
        plt.plot(self.LTXMA[:,0],self.LTXMA[:,2],'ro')
        plt.plot(self.LRXMA[:,0],self.LRXMA[:,2],'bo')
        plt.grid(True)
        plt.axis('equal')

        return


    def define_objects(self):

#        print(self.Ntargets)        

        NormVariation= 2*(np.random.random((self.Ntargets,3))-0.5)
        PosVariation= NormVariation*self.myparams['MaxDeviation'][None,:]
        
        Rflat1d= np.zeros(0)  
        for x,y in zip(self.myparams['RangeList'],self.myparams['NtargetPerRangeList']):
            Rflat1d= np.hstack((Rflat1d,np.repeat(x,y)))    
#            print(x,y,Rflat1d)
            
        Rflat= np.zeros((self.Ntargets,3))
        
        Rflat[:,2]= Rflat1d
        
        Loc= PosVariation+Rflat
        self.Lobj= (Loc/np.linalg.norm(Loc,axis=1)[:,None])*Rflat1d[:,None]

        wRe= 1 + 2*(np.random.random(self.Ntargets)-0.5)/4
        wIm= 1 + 2*(np.random.random(self.Ntargets)-0.5)/4
        
        self.wts= wRe + 1j * wIm

        return


    def define_objects_az_targets(self):

        self.Lobj= np.zeros((0,3),dtype='float32')

        for j in range(self.myparams['RangeList'].size):
            angx= self.myparams['StartingAngle'][j]
            for i in range(self.myparams['NtargetPerRangeList'][j]):
                x= self.myparams['RangeList'][j]*np.sin(np.deg2rad(angx))
                z= self.myparams['RangeList'][j]*np.cos(np.deg2rad(angx))
                y=0                
                p=np.array([x,y,z])
                
                self.Lobj= np.vstack((self.Lobj,p[None,:]))
                
                angx= angx+self.myparams['MaxAngleDeviation'][j]
                
        wRe= 1 + 2*(np.random.random(self.Ntargets)-0.5)/4
        wIm= 1 + 2*(np.random.random(self.Ntargets)-0.5)/4
        
        self.wts= wRe + 1j * wIm

        return


    def define_objects_2d_resolution(self):

        self.Lobj= np.zeros((0,3))
                
        for i in range(self.Nranges):            

                pt1= np.array([0,0,1])

                ptall= pt1*self.myparams['RangeList'][i] 
#                ptall= np.vstack((pt1,pt2))*self.myparams['RangeList'][i] 

                print(i,ptall)
                self.Lobj= np.vstack((self.Lobj,ptall[None,:]))                           

        self.Lobj= np.array([[8,8,self.myparams['RangeList'][0]],[8,-8,self.myparams['RangeList'][1]],[0,0,self.myparams['RangeList'][2]]])

        wRe= 1 + 2*(np.random.random(self.Ntargets)-0.5)/4
        wIm= 1 + 2*(np.random.random(self.Ntargets)-0.5)/4
        
        self.wts= wRe + 1j * wIm
#        self.wts[1:]=0
#        self.wts[0]=1

        return


    def define_motion(self):

        self.Lvel= np.zeros((self.Ntargets,3))
        
        self.Lvel[:,2]= 1
        
        Lobjn= self.Lobj/np.linalg.norm(self.Lobj,axis=1)[:,None]
        self.Lvelproj= np.sum(Lobjn*self.Lvel,axis=1)

        self.Vflat1d= np.zeros(0)
        
        print(self.myparams['MeanVelPerRange'],self.myparams['NtargetPerRangeList'])
        
        count=0
        for x,y in zip(self.myparams['MeanVelPerRange'],self.myparams['NtargetPerRangeList']):            
            newvel= np.repeat(x,y) + np.arange(y)*self.myparams['MaxVelSpread'][count]            
            self.Vflat1d= np.hstack((self.Vflat1d,newvel))
            count +=1                

        self.Lvel[:,2]= self.Vflat1d/self.Lvelproj

        return


    def group_same_index(self,inx,dBc,valu,strengths):
    
        inxg= inx[np.argsort(inx)]
        valug= valu[np.argsort(inx)]
        
        inxgd= np.diff(inxg)
        
        inxgdt= np.where(inxgd==1)[0]
        
        indexlist=[0]
        
        for i in range(len(inxgdt)):
            indexlist.append(inxgdt[i]+1)
    
        indexlist.append(len(inxg))
        
        N= len(indexlist)
    
        valids=[]
        
        for i in range(N-1):
            values= valug[indexlist[i]:indexlist[i+1]]
            valinx= np.where(strengths[values,i]>dBc)[0]
            valids.append(values[valinx])
                        
        return indexlist,valids,N      


    def get_projected_doppler(self):
        
        Lobjn= self.Lobj/np.linalg.norm(self.Lobj,axis=1)[:,None]
        self.Lvelproj= np.sum(Lobjn*self.Lvel,axis=1)

        return
    

    def define_swsequence(self):

        self.txseq= np.hstack((np.arange(self.myparams['Ntx']),np.arange(self.myparams['Ntx'])[::-1][1:]))
        
        self.rxseq= np.tile(np.arange(self.myparams['Nrx']),(self.txseq.size,1)) # velocity in m/s

        return


    def modify_objects(self,iframe):
        
        tframe= iframe*self.myparams['Tframe']

        return tframe


    def get_frame_data(self,iframe,tframe):

        xfftd= np.zeros((self.myparams['Nramps'],self.myparams['Nrx'],self.myparams['Npts']),dtype='complex64')

        rxruninx= np.arange(self.myparams['Nrx'])
        
        for j in range(self.myparams['Nramps']):
            
            tused= tframe + j*self.myparams['Tramp2ramp']      

            Lobjupdate= self.Lobj+self.Lvel*tused
            #Lobjupdate= self.Lobj
            
            jmod= j//self.myparams['NrampsperTX']
            
            #print(jmod)
            
#            Ltx= self.LTXMA[self.txseq[jmod],:][None,:]
            Ltx= self.LTXMA[jmod,:][None,:]
            
            Td= self.comp_distance_matrix_beta(Ltx,self.LRXMA,Lobjupdate,self.myparams['clight'])                            
            phi= 2*np.pi*( self.fa*Td[:,:,None] + self.myparams['Su']*Td[:,:,None]*self.t )        
            tone= np.sin(phi)-1j*self.IQMMnum*np.cos(phi+self.IQMMrad)

            rxselection= rxruninx+jmod*self.myparams['Nrx']

#            print(j,tone.shape,)

            if (self.myparams['ApplyMeasPattern']==1):
                tone_patweighted= self.patgn_for_targets[:,rxselection][:,:,None]*tone
            elif (self.myparams['ApplyMeasPattern']==0):
                tone_patweighted= tone
                                    
            inxF= np.where(Lobjupdate[:,-1]<0)[0]
            
            wts_applied= np.copy(self.wts)
            wts_applied[inxF]=0
    
            sig= np.tensordot(wts_applied,tone_patweighted,(0,0))

            N= self.NoiseScaler*(np.random.randn(self.myparams['Nrx'],self.myparams['Npts'])+1j*np.random.randn(self.myparams['Nrx'],self.myparams['Npts']))
            
            sig= sig+N
            xfftd[j,:,:]= sig
                
        datars= self.get_range_fft(xfftd)

        np.save(self.fpath+'\\raw_data\\Radar_Data_'+str(iframe)+'.npy',xfftd[:,4:8,:])
#        np.save(self.fpath+'\\raw_data\\Radar_Data_'+str(iframe)+'.npy',datars[241-2:241+3,:])
            
        return datars


    def get_range_fft(self,data):
        
        # data = ramp, RX, Range (time)
        
        xff3dchopped= data[:,:,self.myparams['Nskip']:]
        xff_win= xff3dchopped*self.rwin[None,None,:]
        xff_winp= np.pad(xff_win,((0,0),(0,0),(self.myparams['Nskip'],0)),'constant' )
        datarfft= np.fft.fft(xff_winp,axis=2)/self.myparams['Npts']
        
        datars= datarfft[:,:,0:self.myparams['Nfft']].reshape(-1,self.myparams['Nfft'],order='C').T
        
        return datars

    def compute_valid_rangeindex(self,data):
        
        self.Rinx= np.round(np.linalg.norm(self.Lobj,axis=1)/self.myparams['RRes']).astype('int')
                
        return

    def prepare_for_Doppler(self,data):

        self.DNpf= np.zeros((3,2))
        
        p3d= data.reshape(self.Ntargets,self.Nnonrange//self.myparams['Nrx'],self.myparams['Nrx']) # 2d --> 3d, range, rest, Nrx  
        self.preDop4d= p3d.swapaxes(2,1).reshape(-1,self.myparams['Nrx'],self.myparams['Ntx'],self.myparams['NrampsperTX'])# 4d, range, Nrx, Ntx, NrampsperTX
                
        return 
    

    def get_doppler_fft(self,data):
        
        p3d= data.reshape(-1,self.Nnonrange//self.myparams['Nrx'],self.myparams['Nrx']) # 2d --> 3d, range, rest, Nrx  
        p4d= p3d.swapaxes(2,1).reshape(-1,self.myparams['Nrx'],self.myparams['Ntx'],self.myparams['NrampsperTX'])# 4d, range, Nrx, Ntx, NrampsperTX
        p4dcalwin= p4d*self.windop[None,None,None,:]        
#        p4dwz= np.pad(p4dcalwin,((0,0),(0,0),(0,0),(0,self.dzpadlen)),'constant')            
        p4dwz_dffft= np.fft.fftshift(np.fft.fft(p4dcalwin,axis=3),axes=3)
                
        return p4dwz_dffft
    
    def get_doppler_fft_dual_seq(self,data):
        
        p3d= data.reshape(-1,self.Nnonrange//self.myparams['Nrx'],self.myparams['Nrx']) # 2d --> 3d, range, rest, Nrx  
        p4d= p3d.swapaxes(2,1).reshape(-1,self.myparams['Nrx'],self.myparams['Ntx'],self.myparams['NrampsperTX'])# 4d, range, Nrx, Ntx, NrampsperTX

        self.p4dall= np.copy(p4d)

        p4df= p4d[:,:,self.myparams['txdophalf'][0]:self.myparams['txdophalf'][1],:].reshape(-1,self.myparams['Nrx'],self.myparams['NoofRamps1TX']) # range, rx, total no of ramps

        p4dfw= p4df*(np.hanning(self.myparams['NoofRamps1TX']).astype('float32'))[None,None,:]

        p4dfwzp= np.pad(p4dfw,((0,0),(0,0),(0,self.myparams['NoofRamps1TXwOSR']-self.myparams['NoofRamps1TX'])),'constant') 
        
        p4dfwzp_dfft= np.fft.fft(p4dfwzp,axis=2)/self.myparams['NoofRamps1TXwOSR']
               
        return p4dfwzp_dfft


    def get_doppler_fft_second_half_dual_seq(self):

        p4df= self.p4dall[:,:,self.myparams['txaoahalf'][0]:self.myparams['txaoahalf'][1],:] # range, rx, total no of ramps

        p4dfw= p4df*(np.hanning(self.myparams['NrampsperTX']).astype('float32'))[None,None,None,:]

        p4dfwzp= np.pad(p4dfw,((0,0),(0,0),(0,0),(0,self.myparams['NoofRamps1TXwOSR']-self.myparams['NrampsperTX'])),'constant') 
        
        p4dfwzp_dfft= np.fft.fft(p4dfwzp,axis=3)/self.myparams['NrampsperTX']
        
        return p4dfwzp_dfft
        

    def get_valid_RXinx_dual_seq(self,data):
        
        fimages= 10*np.log10(np.mean(np.abs(data)**2,axis=1))+10

        myspurlist,nimage= sts_beamformer.get_2d_spurs_from_float_image(fimages,-34,10)
        
        return myspurlist,nimage
    

    def do_basic_verif(self,iframe,plot_key):

# Range check

        self.Rtargets= np.linalg.norm(self.Lobj,axis=1)
        self.Ntargets= self.Rtargets.size
        
        self.Rbins= np.round(self.Rtargets/self.myparams['RRes']).astype('int')
        
        datars= np.load(self.fpath+'\\raw_data\\Radar_Data_'+str(iframe)+'.npy')
        
        sig_dBm= 20*np.log10(np.abs(datars))

        if (plot_key==1):        
            plt.figure(29384)
            plt.title('Range')
            plt.subplot(2,2,1)
            plt.plot(self.Raxis,sig_dBm[:,0:10])
            for i in range(self.Ntargets):
                plt.axvline(self.Rtargets[i],lw=2,c='m',alpha=0.4)
            plt.grid(True)

# Doppler integer
        
        p4dwz_dffft= self.get_doppler_fft(datars)
        
        pdoppsp= p4dwz_dffft[self.Rbins,:,:,:].swapaxes(3,1)
        
        pdoppen= np.mean(np.abs(pdoppsp)**2,axis=(2,3))
        
        pdoppen_dB= 10*np.log10(pdoppen)
                
        self.get_projected_doppler()
        
        self.Dinttargets= np.round(self.Lvelproj/self.dbinmps).astype('int')+self.myparams['NrampsperTX']//2
        
#        print(pdoppen_dB.shape,self.Dinttargets)

        aL= pdoppen_dB[0,self.Dinttargets[0]-1]
        aC= pdoppen_dB[0,self.Dinttargets[0]]
        aR= pdoppen_dB[0,self.Dinttargets[0]+1]

        bL= pdoppen_dB[1,self.Dinttargets[1]-1]
        bC= pdoppen_dB[1,self.Dinttargets[1]]
        bR= pdoppen_dB[1,self.Dinttargets[1]+1]
        
#        print(aL,aC,aR)
#        print(bL,bC,bR)
               
        self.Dintactual= np.argmax(pdoppen_dB,axis=1)

        if (plot_key==1):  
            plt.title('Doppler')
            plt.subplot(2,2,2)
            plt.plot(pdoppen_dB.T)
            for i in range(self.Ntargets):
                plt.axvline(self.Dinttargets[i],lw=2,c='m',alpha=0.4)
            plt.grid(True)

# Doppler fractional

        # slice both range & intger Doppler

        self.dopresaxis= np.arange(self.myparams['Txfft'])-self.myparams['Txfft']//2
        self.txwin= np.hanning(11)
        
        dcube_fw= p4dwz_dffft[self.Rbins,:,:,self.Dinttargets][:,:,0:11]*self.txwin[None,None,:]
        dcube_ba= p4dwz_dffft[self.Rbins,:,:,self.Dinttargets][:,:,10:21]*self.txwin[None,None,:]

        self.txzpad= self.myparams['Txfft']-11
        
        dcube_fw_zp= np.pad(dcube_fw,((0,0),(0,0),(0,self.txzpad)),'constant')
        dcube_ba_zp= np.pad(dcube_ba,((0,0),(0,0),(0,self.txzpad)),'constant')
        
        dtxfft_fw= np.fft.fftshift(np.fft.fft(dcube_fw_zp,axis=2),axes=2)
        dtxfft_ba= np.fft.fftshift(np.fft.fft(dcube_ba_zp,axis=2),axes=2)

        dtxfft_fw_en= np.mean(np.abs(dtxfft_fw)**2,axis=1)
        dtxfft_ba_en= np.mean(np.abs(dtxfft_ba)**2,axis=1)
        
        dtxfft_fw_en_dB= 10*np.log10(dtxfft_fw_en)
        dtxfft_ba_en_dB= 10*np.log10(dtxfft_ba_en)

        self.inx_fw= np.argmax(dtxfft_fw_en_dB,axis=1)
        self.inx_ba= np.argmax(dtxfft_ba_en_dB,axis=1)
        
        self.Dfraactual= (self.inx_fw+self.inx_ba)/2-self.myparams['Txfft']//2
        self.Dfraactualalter= self.Dfraactual-np.sign(self.Dfraactual)*self.myparams['Txfft']//2
        
        f1a= self.Dfraactual*self.drbinmps
        f2b= self.Dfraactualalter*self.drbinmps

        f1fra= np.zeros(2)
        
        if (aL>=aR):
            f1fra[0]= min(f1a[0],f2b[0])
        else:
            f1fra[0]= max(f1a[0],f2b[0]) 

        if (bL>=bR):
            f1fra[1]= min(f1a[1],f2b[1])
        else:
            f1fra[1]= max(f1a[1],f2b[1])             

        f1= (self.Dintactual-self.myparams['NrampsperTX']//2)*self.dbinmps+self.Dfraactual*self.drbinmps
        f2= (self.Dintactual-self.myparams['NrampsperTX']//2)*self.dbinmps+self.Dfraactualalter*self.drbinmps

        f12= np.vstack((f1,f2)) 
        
        self.falgo= (self.Dintactual-self.myparams['NrampsperTX']//2)*self.dbinmps+f1fra
                
        err= np.abs(self.Lvelproj[None,:]-f12)
        
        inx= np.argmin(err,axis=0)
#        print(inx)
        
        fsoln= f12[inx,np.arange(2)]
#        print('solution: ',fsoln)  
        print('actual: ',np.round(self.Lvelproj,3))
        print('estimation by rule: ',np.round(self.falgo,3))               
        print()
        
#        errf= fsoln-self.Lvelproj
        errf= self.Lvelproj-self.falgo
        
        if (plot_key==1):                  
            plt.title('DopplerRes - forward')
            plt.subplot(2,2,3)
            plt.plot(self.dopresaxis,dtxfft_fw_en_dB.T)        
            plt.grid(True)
    
            plt.title('DopplerRes - backwards')
            plt.subplot(2,2,4)
            plt.plot(self.dopresaxis,dtxfft_ba_en_dB.T)        
            plt.grid(True)
                                
        return p4dwz_dffft, errf

    def get_fractional_doppler_index(self,data,spobj,plot_key):
    
        Rinxu= np.unique(self.Rinx)
        
        ###############################################
        # Get Doppler FFT done on valid ranges
        ###############################################
        
        data_range_sliced= data[Rinxu,:]
        d_dopfft= self.get_doppler_fft(data_range_sliced)
        
        ###############################################
        # get valid integer doppler - knowns only one integer Doppler per range
        ###############################################
        
        d_dopfft_RD= np.mean(np.abs(d_dopfft)**2,axis=(1,2))
        
        print(d_dopfft_RD.shape)
        
        inxR= np.arange(3)
        self.inxD= np.argmax(d_dopfft_RD,axis=1)
        
        data_valid_RDint= d_dopfft[inxR,:,:,self.inxD]
                    
        datafw= data_valid_RDint[:,:,0:self.myparams['Ntxfw']] # valid range, RX, TX
        databa= data_valid_RDint[:,:,self.myparams['Ntxfw']-1:2*self.myparams['Ntxfw']-1] # valid range, RX, TX
        
        # Get Doppler FFT done along valid ranges
        
        datafw_tofocuss= np.transpose(datafw,(2,1,0))
        databa_tofocuss= np.transpose(databa,(2,1,0))
        
        Xfft_fw_dBm,xfw= spobj.fftnD_method_dev(datafw_tofocuss)
        Xfft_ba_dBm,xba= spobj.fftnD_method_dev(databa_tofocuss)
        
        xfw_rxmean= np.mean(np.abs(xfw)**2,axis=1)
        xba_rxmean= np.mean(np.abs(xba)**2,axis=1)
        
        xfw_rxmean_dBm= 10*np.log10(xfw_rxmean)
        xba_rxmean_dBm= 10*np.log10(xba_rxmean)
        
        xfw_rxmean_dBc= xfw_rxmean_dBm-np.amax(xfw_rxmean_dBm,axis=0)
        xba_rxmean_dBc= xba_rxmean_dBm-np.amax(xba_rxmean_dBm,axis=0)
        
        inxDf_fw= scsg.argrelextrema(xfw_rxmean_dBc,np.greater,axis=0,mode='wrap')
        inxDf_ba= scsg.argrelextrema(xba_rxmean_dBc,np.greater,axis=0,mode='wrap')
        
        indexlist,valids_fw,Nx= self.group_same_index(inxDf_fw[1],-6,inxDf_fw[0],xfw_rxmean_dBc)
        indexlist,valids_ba,Nx= self.group_same_index(inxDf_ba[1],-6,inxDf_ba[0],xba_rxmean_dBc)

        plt.figure(4301)
        plt.subplot(2,2,1)
        plt.title('Range')        
        P_rfft= 10*np.log10(np.mean(np.abs(data)**2,axis=1))
        raxis= np.arange(self.myparams['Npts']//2)        
        plt.plot(raxis,P_rfft,lw=2)
        plt.xlabel('Range Index')
        plt.grid(True)
        for i in self.Rinx:
            plt.axvline(i,c='m',lw=2)

        plt.subplot(2,2,2)
        plt.title('Doppler')        
        P_dfft= 10*np.log10(d_dopfft_RD.T)
        daxis= np.arange(self.myparams['NrampsperTX'])        
        plt.plot(daxis,P_dfft,lw=2)
        plt.xlabel('Doppler Integer Index')
        plt.grid(True)
        for i in self.inxD:
            plt.axvline(i,c='m',lw=2)

        plt.subplot(2,2,3)
        plt.title('Doppler Fractional Forward')        
        P_dffft= xfw_rxmean_dBc
        dfaxis= np.arange(self.myparams['Txfft'])        
        plt.plot(dfaxis,P_dffft,lw=2)
        plt.xlabel('Doppler Fractional Index')
        plt.grid(True)
        for i in range(len(valids_fw)):
            valx= valids_fw[i]
            for j in valx:
                plt.axvline(j,c='m',lw=2)
            

        plt.subplot(2,2,4)
        plt.title('Doppler Fractional Backwards')        
        P_dffft= xba_rxmean_dBc
        dfaxis= np.arange(self.myparams['Txfft'])        
        plt.plot(dfaxis,P_dffft,lw=2)
        plt.xlabel('Doppler Fractional Index')
        plt.grid(True)

        for i in range(len(valids_ba)):
            valx= valids_ba[i]
            for j in valx:
                plt.axvline(j,c='m',lw=2)
                                    
        return datafw,databa,valids_fw,valids_ba


    def gen_all_possible_fractional(self,datafw,databa,valids_fw,valids_ba):

        self.mbinlist=[]        

        for i in range(self.Nranges):        
            pairdata= np.array(list(itr.product(valids_fw[i],valids_ba[i])))        
#            mbins= np.round(np.mean(pairdata,axis=1)).astype('int')        
            mbins= np.mean(pairdata,axis=1)        

            inxH= np.where(mbins>=(self.myparams['Txfft']//2))[0]
            inxL= np.where(mbins<(self.myparams['Txfft']//2))[0]
            
            mbinsc= np.zeros_like(mbins)        
            mbinsc[inxH]=  mbins[inxH]-self.myparams['Txfft']//2
            mbinsc[inxL]=  mbins[inxL]+self.myparams['Txfft']//2                
            self.mbinlist.append(np.vstack((mbins,mbinsc)).T.flatten())
                
        return


    def generate_all_spectrums(self,datafw,databa):

        import matplotlib as mpl

        label_size = 10
        mpl.rcParams['xtick.labelsize'] = label_size 
        mpl.rcParams['ytick.labelsize'] = label_size 
    
        N= len(self.mbinlist)
        
        for i in range(N):
            
            Mcases= self.mbinlist[i].size
            
            plt.figure(i+30000)
            plt.title('Case-'+str(i))
            for j in range(Mcases):
                plt.subplot(4,2,j+1)
                fbmean= self.mbinlist[i][j]
                dop_comp= (self.inxD[i]-self.myparams['NrampsperTX']//2)*self.dbinmps+fbmean*self.drbinmps
                print(i,j,fbmean,dop_comp)                
                dop_freq= dop_comp/(self.myparams['lamo']/2)
                DCM= np.exp(-1j*2*np.pi*self.dTtx*dop_freq*np.arange(self.myparams['Ntxfw']))

                datafw_cor= datafw[i,:,:]*DCM[None,:]
                databa_cor= databa[i,:,:]*DCM[None,:]

                ula_fw= datafw_cor[np.array([15,14,13,12]),:].flatten(order='F')
                ula_ba= databa_cor[np.array([12,13,14,15]),:].flatten(order='F')
                
                ula_fw_fft= np.fft.fftshift(np.fft.fft(ula_fw))
                ula_ba_fft= np.fft.fftshift(np.fft.fft(ula_ba))[::-1]
                
                ula_fw_fft_dBm= 10*np.log10(np.abs(ula_fw_fft)**2)
                ula_ba_fft_dBm= 10*np.log10(np.abs(ula_ba_fft)**2)
                plt.title('Case '+str(i)+' Mean Freq Bin '+str(np.round(dop_comp,3)),fontsize=8)
                plt.plot(ula_fw_fft_dBm,'-b',lw=2,alpha=0.5)
                plt.plot(ula_ba_fft_dBm,'-m',lw=2,alpha=0.5)
                
                doppgt= np.round(self.Lvelproj.reshape(-1,2)[i,:],2)
                
                dactual= ','.join(list(doppgt.astype('str')))
                mylegend1= 'Actual: '+dactual
                mylegend2= ' estim: '+str(np.round(dop_comp,2))
                print(len(mylegend1+mylegend2))                
                plt.legend([mylegend1,mylegend2])
                alldata= np.vstack((ula_fw_fft_dBm,ula_ba_fft_dBm))
                maxv= np.amax(alldata)
                plt.axis([0,44,maxv-25,maxv+5])
                plt.grid(True)
                
        return DCM


    def rotate_targets_as_per_positioner(self,Pin,Azmax,Elmax,AzCstep,ElCstep):
    
        ###########################################
        # Add bore-sight reference direction:
        ###########################################
    
        Npts= Pin.shape[0]
        
        refdir= np.array([0,0,1])
        Pall= np.vstack((refdir[None,:],Pin))
        
        ###########################################
        # Add bore-sight reference direction:
        ###########################################
        
        NazC= np.round(Azmax/AzCstep*2+1).astype('int')
        NelC= np.round(Elmax/ElCstep*2+1).astype('int')
        
        AzangC= np.linspace(-Azmax,+Azmax,NazC)
        ElangC= np.linspace(-Elmax,+Elmax,NelC)
            
        uRy= np.array([0,1,0])
        
        Pts_az= sts_vector.rotate_around_vector_tensor(uRy,AzangC,Pall)
        
        ref_boresight= Pts_az[:,:,0]
        
        Paccnp= np.zeros((0,3,Npts+1))
           
        for i in range(NazC):    
            uVc= -np.cross(uRy,ref_boresight)[i,:]
            Pts_az_el= sts_vector.rotate_around_vector_tensor(uVc,ElangC,Pts_az[i,:,:].T)
            Paccnp= np.vstack((Paccnp,Pts_az_el))
        
        return Paccnp


    def prepate_pattern(self,patdatapath):

        json_fname= patdatapath+'ui_defaults.json'
        entry_defaults= sts_beamformer.load_json_setting_with_inputfile(json_fname)

        Azmax,Elmax,AzCstep,ElCstep,AzFstep,ElFstep,en_plot= entry_defaults['Azmax'],entry_defaults['Elmax'],entry_defaults['Azstep'],entry_defaults['Elstep'],entry_defaults['Azstep'],entry_defaults['Elstep'],0 
        
        LuvC,LuvF,NazC,NelC,NazF,NelF= sts_beamformer.comp_direction_vectors(Azmax,Elmax,AzCstep,ElCstep,AzFstep,ElFstep,en_plot)
        
        self.LuvC= LuvC
        
        pat= np.load(patdatapath+'\\cal\\P_mat.npy')
        patn=pat/np.amax(pat)
        self.patvn= np.sqrt(patn)

        self.Ndir= np.prod(self.patvn.shape[0:2])
        
        return 


    def get_gain_across_targets(self):
        
        Lobjn= self.Lobj/np.linalg.norm(self.Lobj,axis=1)[:,None]        
        target_ip= np.abs(np.tensordot(Lobjn,self.LuvC,(1,1)))
        
        pkinx= np.argmax(target_ip,axis=1)
        self.patgn_for_targets= self.patvn.reshape(self.Ndir,-1,order='C')[pkinx,:]
        
        return


    def sts_show_board_sw_sequence(self,entry_defaults,show_plot):
    
        plt.close('all')
        
        factx= 0.5e-3
        bpath= '..\\media\\'+entry_defaults['pFWSelection']+'\\antenna\\'
    
        if not os.path.exists(bpath):
            print('Error - board file does not exist - returning')        
        
        g= np.loadtxt(bpath+'LTXMA.txt')
        h= np.loadtxt(bpath+'LRXMA.txt')
        
        print('----------------------')
        print('TX antenna locations:')
        print('----------------------')
        print(g)
        print('----------------------')
        print()
        print('----------------------')
        print('RX antenna locations:')
        print('----------------------')
        print(h)
        print('----------------------')

        if (show_plot==1):        
            plt.figure(19812000,figsize=(16,9))    
            plt.title('Board with Sensor numbered')    
            for i in range(g.shape[0]):
                plt.plot(g[i,0],g[i,1],'bo')
                plt.text(g[i,0]+np.random.randn()*factx,g[i,1]+np.random.randn()*factx,'TX'+str(i),ha='center',color='blue',fontsize=8)
        
            for i in range(h.shape[0]):
                plt.plot(h[i,0],h[i,1],'rs')
                plt.text(h[i,0]+np.random.randn()*factx,h[i,1]+np.random.randn()*factx,'RX'+str(i),ha='center',color='red',fontsize=8)
                
            plt.grid(True)
            plt.gca().set_aspect('equal', adjustable='box')    
            plt.show(block=False) 
    
    # board with switching order marked
    
        TxSelSeqnp= np.array(entry_defaults['TxSelSeq'])
        
        gsw= g[TxSelSeqnp,:]

        if (show_plot==1):               
            plt.figure(198120331,figsize=(16,9))    
            plt.title('Board Marked with Switching Order')    
            for i in range(gsw.shape[0]):
                plt.plot(gsw[i,0],gsw[i,1],'bo')
                plt.text(gsw[i,0]+np.random.randn()*factx,gsw[i,1]+np.random.randn()*factx,'TXsw-'+str(i)+' Sen-'+str(TxSelSeqnp[i]),ha='center',color='blue',fontsize=8)
        
            for i in range(h.shape[0]):
                plt.plot(h[i,0],h[i,1],'rs')
                plt.text(h[i,0]+np.random.randn()*factx,h[i,1]+np.random.randn()*factx,'RX'+str(i),ha='center',color='red',fontsize=8)
                
            plt.grid(True)
            plt.gca().set_aspect('equal', adjustable='box')    
            plt.show(block=False) 

        self.LTXMA= sts_vector.rotate_around_vector(np.array([1,0,0]),self.myparams['AntRot'],gsw)
        self.LRXMA= sts_vector.rotate_around_vector(np.array([1,0,0]),self.myparams['AntRot'],h)
            
        return

    