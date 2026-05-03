# -*- coding: utf-8 -*-
"""
Created on Sun Dec 16 19:32:25 2018

@author: Apu
"""
import sys
sys.path.append("..")

import numpy as np
from pylibs import sts_spectral_estimation

class spest:

    def __init__(self,Nsen,Nfft,Nite,dlambda):
        
        self.Nsen= Nsen
        self.Nfft= Nfft
        self.Nite= Nite
        self.dlambda= dlambda
        self.fs= 1/dlambda
                
        Mharmonics= np.arange(Nsen)
        Ktones= np.arange(Nfft)
        self.Am= np.exp(1j*(2*np.pi/Nfft)*np.outer(Mharmonics,Ktones)) # steering vector
        self.Amh= self.Am.conj().T
        
        faxisn= np.linspace(0,1,Nfft)-0.5
        self.faxis= np.rad2deg(np.arcsin(faxisn*self.fs))
                    
        return


    def get_time_series_collaterals(self,fst):
        
        self.fst= fst        
        self.faxist= (np.linspace(0,1,self.Nfft)-0.5)*self.fst
        
        return


    def get_time_series_inputdata(self,Ncases,SNR,tone_sep):
        
        delta= (self.fst/self.Nsen)/tone_sep
        
        ftone= np.array([-self.fst/2.5,-self.fst/4,0,+self.fst/4,+self.fst/4+delta])
        
        mtone= np.random.randn(Ncases,ftone.size)+1j*np.random.randn(Ncases,ftone.size)
        
        mtone= mtone*np.array([1,1,1,0,0])+np.array([0,0,0,1,1])

        t= np.arange(self.Nsen)/self.fst    
        fcexp= np.exp(1j*2*np.pi*np.outer(ftone,t))
        
        fsig= np.dot(mtone,fcexp)
        
        S= 20*np.log10(np.linalg.norm(mtone[-2:]))+10    
        V= S-SNR-10*np.log10(1/self.Nsen)
        L= 10**((V-10)/20) # noise scaling factor
        
        N= L*(np.random.randn(Ncases,self.Nsen)+1j*np.random.randn(Ncases,self.Nsen))/np.sqrt(2)
        
        self.fsigt= fsig+N
        
        self.ftone= ftone
                        
        return

    
    def do_levinson_durbin(self,rx):
        
        p = rx.size-1
        
        a= np.array([1])
        e= rx[0]
        
        alist= []
        alist.append(a)
        elist= []
        elist.append(e)
        
        Ap= np.diag(np.ones(p+1)).astype('complex64')
        
        for j in range(1,p+1):    
            g= -np.dot(rx[1:j+1],np.flipud(a))/e
            a= np.append(a,0) + g*np.append(0,np.conj(np.flipud(a)))
            e= e*(1-np.abs(g)**2)
            Ap[j::-1,j]= a 
            #print(j,e,a)
            alist.append(a)
            elist.append(e)
    
        Dinv= np.diag(1/np.array(elist))    
        Rminv_LDU= np.dot(np.dot(Ap,Dinv),np.conj(Ap.T))
    
        return Rminv_LDU,Dinv,Ap,alist,elist


    def gen_input_test_case_001(self,Ncases,SNR,key_SNR,key_MC,key_Cal,S21,pCalmax):
        
        Theta_Delt= 70/(self.Nsen*self.dlambda)
        
        tone_mean= np.array([10])
        tone_sep= np.array([2.5])
        stoneloc= np.array([-15,20,40])
        
        Ntwot= tone_mean.size
        Nsing= stoneloc.size
        Ntone= 2*Ntwot+Nsing
                
        
        tones=[]
        for i in range(Ntwot):
            tones.append(tone_mean[i]-Theta_Delt/tone_sep[i]/2)
            tones.append(tone_mean[i]+Theta_Delt/tone_sep[i]/2)


        for i in range(Nsing):
            tones.append(stoneloc[i])
        
        ftone= np.array(tones)

#        mtone= np.random.randn(Ncases,Ntone)+1j*np.random.randn(Ncases,Ntone)
        mtone= np.ones((Ncases,Ntone))
        
        fsig= np.zeros((Ncases,self.Nsen),dtype='complex64')
        
        #print(ftone.shape)
        #print(mtone.shape)
        
        for i in range(Ncases):                
            fsig[i,:]= sts_spectral_estimation.gen_complextone_aoa(self.Nsen,key_SNR,key_MC,key_Cal,SNR,S21,pCalmax,ftone,mtone[i,:],self.dlambda)

        return fsig,tones


    def gen_input_test_case_singletarget(self,Azmax,Nangles):
        
        key_SNR= 40
        key_MC= 0
        key_Cal= 0
        pCalmax= 0
        SNR= 100
        S21= -40
        
        ftone= np.linspace(-Azmax,Azmax,Nangles)
        mtone= np.ones(Nangles)        

        fsig= np.zeros((Nangles,self.Nsen),dtype='complex64')
        
        for i in range(Nangles):                
            fsig[i,:]= sts_spectral_estimation.gen_complextone_aoa(self.Nsen,key_SNR,key_MC,key_Cal,SNR,S21,pCalmax,ftone[np.array(i)],mtone[np.array(i)],self.dlambda)

        return fsig

    
    def iaa_method(self,datain):
        
        Ncas= datain.shape[0]
        pssp= np.zeros((Ncas,self.Nfft))
        
        for i in range(Ncas):

            dfft= np.fft.fft(datain[i,:])
            pk= np.abs(dfft)**2
            
            for k in range(self.Nite):

                corout= np.fft.fft(pk)[0:self.Nsen]    
                ACM= sts_spectral_estimation.vtoeplitz(corout.reshape(1,-1))
                Rm= ACM[0,:,:].T    
                invRm= np.linalg.inv(Rm)
            
                Phi_n= np.dot(self.Amh,np.dot(invRm,datain[i,:]))
                Phi_d= np.einsum('jp,pj->j',self.Amh,np.dot(invRm,self.Am))
                
                pknew= Phi_n/Phi_d                
                pk= np.abs(pknew)**2

            pssp[i,:]= pk
        
        
        pssp_dBm= 10*np.log10(pssp)+10
        pssps_dBm= np.fft.fftshift(pssp_dBm,axes=1)

        return pssps_dBm


    def iaa_method_dev(self,datain):
        
        Ncas= datain.shape[0]
        pssp= np.zeros((Ncas,self.Nfft))
        
        for i in range(Ncas):

            dfft= np.fft.fft(np.pad(datain[i,:],((0,self.Nfft-self.Nsen)),'constant'))
            pk= np.abs(dfft)**2*0+1
            print(pk.shape)
            
            for k in range(self.Nite):

                corout= np.fft.fft(pk)[0:self.Nsen]
                invRm,Dinv,Ap,alist,elist= self.do_levinson_durbin(corout)
            
                Phi_n= np.dot(self.Amh,np.dot(invRm,datain[i,:]))
                Phi_d= np.einsum('jp,pj->j',self.Amh,np.dot(invRm,self.Am))
                
                pknew= Phi_n/Phi_d                
                pk= np.abs(pknew)**2

            pssp[i,:]= pk
        
        
        pssp_dBm= 10*np.log10(pssp)+10
        pssps_dBm= np.fft.fftshift(pssp_dBm,axes=1)

        return pssps_dBm


    def iaa_method_dev2(self,datain):
        
        Ncas= datain.shape[0]
        pssp= np.zeros((Ncas,self.Nfft))
        
        for i in range(Ncas):

            dfft= np.fft.fft(np.pad(datain[i,:],((0,self.Nfft-self.Nsen)),'constant'))
            pk= np.abs(dfft)**2
            print(pk.shape)
            
            for k in range(10):

                corout= np.fft.fft(pk)[0:self.Nsen]
                invRm,Dinv,Ap,alist,elist= self.do_levinson_durbin(corout)
            
                Phi_n= np.fft.fft(np.dot(invRm,datain[i,:]),self.Nfft)#.conj()
                Phi_d= np.einsum('jp,pj->j',self.Amh,np.dot(invRm,self.Am))
                
                pknew= Phi_n/Phi_d                
                pk= np.abs(pknew)**2

            pssp[i,:]= pk
        
        
        pssp_dBm= 10*np.log10(pssp)+10
        pssps_dBm= np.fft.fftshift(pssp_dBm,axes=1)

        return pssps_dBm


    def iaa_method_dev3(self,datain):
        
        Ncas= datain.shape[0]
        pssp= np.zeros((Ncas,self.Nfft))
        
        for i in range(Ncas):

            dfft= np.fft.fft(np.pad(datain[i,:],((0,self.Nfft-self.Nsen)),'constant'))
            pk= np.abs(dfft)**2
            print(pk.shape)
            
            for k in range(self.Nite):

                corout= np.fft.fft(pk)[0:self.Nsen]
                invRm,Dinv,Ap,alist,elist= self.do_levinson_durbin(corout)
            
                Phi_n= np.fft.fft(np.dot(invRm,datain[i,:]),self.Nfft)
                
                diagsum= np.array([np.trace(invRm,offset=j) for j in range(self.Nsen-1,-self.Nsen,-1)])
                
                Phi_d= np.fft.fft(diagsum,self.Nfft)
                                
                pknew= Phi_n/Phi_d                
                pk= np.abs(pknew)**2

            pssp[i,:]= pk
        
        
        pssp_dBm= 10*np.log10(pssp)+10
        pssps_dBm= np.fft.fftshift(pssp_dBm,axes=1)

        return pssps_dBm


    def iaa_method_dev4(self,datain):
# 2014 update
# Weighted SPICE: A Unifying Approach for Hyperparameter-Free Sparse Estimation Petre Stoica, Dave Zachariah, Jian Li
# Eq 36        
        
        Ncas= datain.shape[0]
        pssp= np.zeros((Ncas,self.Nfft))
        
        for i in range(Ncas):

            dfft= np.fft.fft(np.pad(datain[i,:],((0,self.Nfft-self.Nsen)),'constant'))
            pk= np.abs(dfft)**2
            print(pk.shape)
            
            for k in range(self.Nite):

                corout= np.fft.fft(pk)[0:self.Nsen]
                invRm,Dinv,Ap,alist,elist= self.do_levinson_durbin(corout)
            
                Phi_n= np.fft.fft(np.dot(invRm,datain[i,:]),self.Nfft)
                
                diagsum= np.array([np.trace(invRm,offset=j) for j in range(self.Nsen-1,-self.Nsen,-1)])
                
                Phi_d= np.fft.fft(diagsum,self.Nfft)
                                
                pknew= Phi_n/Phi_d                
                pk= np.sqrt(pk)*np.abs(pknew)

            pssp[i,:]= pk
        
        
        pssp_dBm= 10*np.log10(pssp)+10
        pssps_dBm= np.fft.fftshift(pssp_dBm,axes=1)

        return pssps_dBm


    def iaa_method_dev4_unshifted(self,datain):
# created during height debug with Sai: 22/07        
# 2014 update
# Weighted SPICE: A Unifying Approach for Hyperparameter-Free Sparse Estimation Petre Stoica, Dave Zachariah, Jian Li
# Eq 36        
        
        Ncas= datain.shape[0]
        pssp= np.zeros((Ncas,self.Nfft))
        
        for i in range(Ncas):

            dfft= np.fft.fft(np.pad(datain[i,:],((0,self.Nfft-self.Nsen)),'constant'))
            pk= np.abs(dfft)**2
            print(pk.shape)
            
            for k in range(self.Nite):

                corout= np.fft.fft(pk)[0:self.Nsen]
                invRm,Dinv,Ap,alist,elist= self.do_levinson_durbin(corout)
            
                Phi_n= np.fft.fft(np.dot(invRm,datain[i,:]),self.Nfft)
                
                diagsum= np.array([np.trace(invRm,offset=j) for j in range(self.Nsen-1,-self.Nsen,-1)])
                
                Phi_d= np.fft.fft(diagsum,self.Nfft)
                                
                pknew= Phi_n/Phi_d                
                pk= np.sqrt(pk)*np.abs(pknew)

            pssp[i,:]= pk
        
        
        pssp_dBm= 10*np.log10(pssp)+10

        return pssp_dBm


    def focus_method_dev1(self,datain,Niterf): # ideal implementation with inv

# IEEE TRANSACTIONS ON SIGNAL PROCESSING, VOL. 45, NO. 3, MARCH 1997
# Sparse Signal Reconstruction from Limited Data Using FOCUSS: A Re-weighted Minimum Norm Algorithm
        
        xold= np.dot(datain,np.conj(self.Am)) # starting estimate

        for i in range(Niterf):
            W= np.diag(np.abs(xold))
            AW= np.dot(self.Am,W)
            AWi= np.linalg.pinv(AW)
            q= np.dot(AWi,datain)
            x= np.dot(W,q)
            err= np.linalg.norm(x-xold)
            print('Iteration: ',i,' Error: ',err)
            xold= np.copy(x)

        pssp_dBm= 20*np.log10(x)+10
        pssps_dBm= np.fft.fftshift(pssp_dBm)
        
        return pssps_dBm

# Ref: Sparse Solutions to Linear Inverse Problems With Multiple Measurement Vectors, Shane F. Cotter
# IEEE TRANSACTIONS ON SIGNAL PROCESSING, VOL. 53, NO. 7, JULY 2005

    def mfocus_method_dev2(self,datain,Niterf,p): # ideal implementation with SVD
        
        r= 1-p/2
        xold= np.dot(self.Amh,datain) # starting estimate

        for i in range(Niterf):    
            ck= np.linalg.norm(xold,axis=1)
            dk= ck**r
            Akp1= self.Am*dk[None,:] # post multiplication with diag is column multiplication
            Akp1h= Akp1.T.conj()            
            Akps= np.dot(Akp1,Akp1h) #+ lamd*I            
            U,s,Vh= np.linalg.svd(Akps)                
            phi= s**2/(s**2+np.amin(s)**2) # Tikhonov regularization factor
        
# Ref: https://www.math.unipd.it/~dottmath/corsi2014/lecturenotes/Nagy/Lecture3.pdf
            
            Akpsi= np.dot(Vh.T.conj(),U.T.conj()*(phi[:,None]/s[:,None])) # regularized inverse of Akps
                
            Qkp1= np.dot(Akp1h,np.dot(Akpsi,datain))
            
            Xkp1= dk[:,None]*Qkp1  # pre multiplication with diag is row multiplication
            
            err= np.linalg.norm(Xkp1-xold)
            normx= np.linalg.norm(Xkp1)
            B= np.dot(self.Am,Xkp1)
            normres= np.linalg.norm(B-datain)
            
            print('Iteration: ',i,' delta in x, norm of x, norm of Ax-b: ',err.round(2),normx.round(2),normres.round(2))
            xold= np.copy(Xkp1)


        pssp_dBm= 20*np.log10(np.abs(Xkp1))+10
        pssps_dBm= np.fft.fftshift(pssp_dBm,axes=0)
        
        return pssps_dBm,Xkp1,np.fft.fftshift(ck) # spectrum with fftshift, x values, norm of x along mmv


    def batch_mfocus_method_dev1(self,datain,Niterf,p): # for time series for multiple range

# datain: [time samples, mmv, batch]

        Nrang= datain.shape[2]
        Nsamp= datain.shape[0]
        Nmmve= datain.shape[1]
        
        r= 1-p/2
        xold= np.tensordot(self.Amh,datain,(1,0)) # starting estimate

        for i in range(Niterf):    
            ck= np.linalg.norm(xold,axis=1)
            dk= ck**r
            Akp1= self.Am[:,:,None]*dk[None,:,:] # post multiplication with diag is column multiplication
            Akp1h= Akp1.swapaxes(1,0).conj()            
            Akps= np.einsum('ijk,jpk->ipk',Akp1,Akp1h) #+ lamd*I  
            
            U=  np.zeros_like(Akps)
            Vh= np.zeros_like(Akps)
            s=  np.zeros((Nsamp,Nrang))
            
            for j in range(Nrang):            
                U[:,:,j],s[:,j],Vh[:,:,j]= np.linalg.svd(Akps[:,:,j])
                
            phi= s**2/(s**2+np.amin(s,axis=0)[None,:]**2) # Tikhonov regularization factor
            regfact= phi/s
            Us= U*regfact[None,:,:]
            Akpsi= np.einsum('ijk,mik->jmk',Vh,Us)
                
            Qkp1= np.dot(Akp1h,np.dot(Akpsi,datain))
            
            Xkp1= dk[:,None]*Qkp1  # pre multiplication with diag is row multiplication
            
            err= np.linalg.norm(Xkp1-xold)
            normx= np.linalg.norm(Xkp1)
            B= np.dot(self.Am,Xkp1)
            normres= np.linalg.norm(B-datain)
            
            print('Iteration: ',i,' delta in x, norm of x, norm of Ax-b: ',err.round(2),normx.round(2),normres.round(2))
            xold= np.copy(Xkp1)


        pssp_dBm= 20*np.log10(np.abs(Xkp1))+10
        pssps_dBm= np.fft.fftshift(pssp_dBm,axes=0)
        
        return pssps_dBm,Xkp1,np.fft.fftshift(ck) # spectrum with fftshift, x values, norm of x along mmv


    def batch_mfocus_method_dev2(self,datain,Niterf,p):

        Nrang= datain.shape[2]
        Nsamp= datain.shape[0]
        
        r= 1-p/2
        xold= np.tensordot(self.Amh,datain,(1,0)) # starting estimate

        for i in range(Niterf):    
            ck= np.linalg.norm(xold,axis=1)
            dk= ck**r
            Akp1= self.Am[:,:,None]*dk[None,:,:] # post multiplication with diag is column multiplication
            Akp1h= Akp1.swapaxes(1,0).conj()            
            Akps= np.einsum('ijk,jpk->ipk',Akp1,Akp1h) #+ lamd*I  
            
            U=  np.zeros_like(Akps)
            Vh= np.zeros_like(Akps)
            s=  np.zeros((Nsamp,Nrang))
            
            for j in range(Nrang):            
                U[:,:,j],s[:,j],Vh[:,:,j]= np.linalg.svd(Akps[:,:,j])
                
            phi= s**2/(s**2+np.amin(s,axis=0)[None,:]**2) # Tikhonov regularization factor
            regfact= phi/s
            Us= U*regfact[None,:,:]
            Akpsibatch= np.einsum('ijk,mik->jmk',Vh,Us) # pinv

            Qkp1h= np.einsum('ijk,ipk->jpk',Akp1,Akpsibatch) # matrix for pr-multiplying B
            Qkp1hc= Qkp1h.conj()
            Ainvb= np.einsum('ijk,jpk->ipk',Qkp1hc,datain) # multiplying with B
            
            Xkp1= dk[:,None,:]*Ainvb  # pre multiplication with diag is row multiplication
                        
            print('Iteration: ',i)
            xold= np.copy(Xkp1)


        pssp_dBm= 20*np.log10(np.abs(Xkp1))+10
        pssps_dBm= np.fft.fftshift(pssp_dBm,axes=0)

        return pssps_dBm,Xkp1
    

    def mfocus_batch_check(self,datain,Niterf,p): # this works from user defined dictionary

        Niterf=1
        
        r= 1-p/2

        Nrang= datain.shape[2]
        Nsamp= datain.shape[0]
        Nmmve= datain.shape[1]
        
        r= 1-p/2
        xold= np.tensordot(self.Amh,datain,(1,0)) # starting estimate

        for i in range(Niterf):    
            ck= np.linalg.norm(xold,axis=1)
            dk= ck**r
            Akp1= self.Am[:,:,None]*dk[None,:,:] # post multiplication with diag is column multiplication
            Akp1h= Akp1.swapaxes(1,0).conj()            
            Akps= np.einsum('ijk,jpk->ipk',Akp1,Akp1h) #+ lamd*I  
            
            U=  np.zeros_like(Akps)
            Vh= np.zeros_like(Akps)
            s=  np.zeros((Nsamp,Nrang))
            
            for j in range(Nrang):            
                U[:,:,j],s[:,j],Vh[:,:,j]= np.linalg.svd(Akps[:,:,j])
                
            phi= s**2/(s**2+np.amin(s,axis=0)[None,:]**2) # Tikhonov regularization factor
            regfact= phi/s
            Us= U*regfact[None,:,:]
            Akpsibatch= np.einsum('ijk,mik->jmk',Vh,Us) # pinv

            Qkp1h= np.einsum('ijk,ipk->jpk',Akp1,Akpsibatch) # matrix for pr-multiplying B
            Qkp1hc= Qkp1h.conj()
            Ainvb= np.einsum('ijk,jpk->ipk',Qkp1hc,datain) # multiplying with B
                        
###########################
        myQkp1= []    

        for j in range(datain.shape[2]):
            r= 1-p/2
            xold= np.dot(self.Amh,datain[:,:,j]) # starting estimate
    
            for i in range(Niterf):    
                ck= np.linalg.norm(xold,axis=1)
                dk= ck**r
                Akp1= self.Am*dk[None,:] # post multiplication with diag is column multiplication
                Akp1h= Akp1.T.conj()            
                Akps= np.dot(Akp1,Akp1h) #+ lamd*I            
                U,s,Vh= np.linalg.svd(Akps)                
                phi= s**2/(s**2+np.amin(s)**2) # Tikhonov regularization factor
            
    # Ref: https://www.math.unipd.it/~dottmath/corsi2014/lecturenotes/Nagy/Lecture3.pdf
                
                Akpsi= np.dot(Vh.T.conj(),U.T.conj()*(phi[:,None]/s[:,None])) # regularized inverse of Akps
                    
                Qkp1= np.dot(Akp1h,np.dot(Akpsi,datain[:,:,j]))
                myQkp1.append(Qkp1)
            

        return Ainvb,myQkp1


    def mfocus_method_dev3(self,A,datain,Niterf,p): # this works from user defined dictionary
        
        r= 1-p/2
        
        Ah= A.T.conj()
        xold= np.dot(Ah,datain) # starting estimate

        for i in range(Niterf):    
            ck= np.linalg.norm(xold,axis=1)
            dk= ck**r
            Akp1= A*dk[None,:] # post multiplication with diag is column multiplication
            Akp1h= Akp1.T.conj()            
            Akps= np.dot(Akp1,Akp1h) #+ lamd*I            
            U,s,Vh= np.linalg.svd(Akps)                
            phi= s**2/(s**2+np.amin(s)**2) # Tikhonov regularization factor
        
# Ref: https://www.math.unipd.it/~dottmath/corsi2014/lecturenotes/Nagy/Lecture3.pdf
            
            Akpsi= np.dot(Vh.T.conj(),U.T.conj()*(phi[:,None]/s[:,None])) # regularized inverse of Akps
                
            Qkp1= np.dot(Akp1h,np.dot(Akpsi,datain))
            
            Xkp1= dk[:,None]*Qkp1  # pre multiplication with diag is row multiplication
            
            err= np.linalg.norm(Xkp1-xold)
            normx= np.linalg.norm(Xkp1)
            B= np.dot(A,Xkp1)
            normres= np.linalg.norm(B-datain)
            
            print('Iteration: ',i,' delta in x, norm of x, norm of Ax-b: ',err.round(2),normx.round(2),normres.round(2))
            xold= np.copy(Xkp1)


        pssp_dBm= 20*np.log10(np.abs(Xkp1))+10
        pssps_dBm= np.fft.fftshift(pssp_dBm,axes=0)
        
        return pssps_dBm,Xkp1

               
    def iaa_method_dev5(self,datain):
        
        Ncas= datain.shape[0]
        pssp= np.zeros((Ncas,self.Nfft))
        
        for i in range(Ncas):

            dfft= np.fft.fft(np.pad(datain[i,:],((0,self.Nfft-self.Nsen)),'constant'))
            pk= np.abs(dfft)**2
            #print(pk.shape)
            
            for k in range(self.Nite):

                corout= np.fft.fft(pk)[0:self.Nsen]
                invRm,Dinv,Ap,alist,elist= self.do_levinson_durbin(corout)
            
                Phi_n= np.fft.fft(np.dot(invRm,datain[i,:]),self.Nfft)
                
                diagsum= np.array([np.trace(invRm,offset=j) for j in range(self.Nsen-1,-self.Nsen,-1)])
                
                Phi_d= np.fft.fft(diagsum,self.Nfft)
                                
                pknew= Phi_n/Phi_d                
                pk= np.abs(pknew)**2

            pssp[i,:]= pk
        
        
        pssp_dBmx= 10*np.log10(pssp)+10
        pssps_dBm= np.fft.fftshift(pssp_dBmx,axes=1)
        
        pkinx= np.argmax(pssps_dBm,axis=1)

        return pssps_dBm,pkinx


    def capon_method_textbook(self,datain):
        
        Ncas= datain.shape[0]
        pssp= np.zeros((Ncas,self.Nfft))
        
        for i in range(Ncas):
            rxx= sts_spectral_estimation.sts_correlate(datain)
            invRm,Dinv,Ap,alist,elist= self.do_levinson_durbin(rxx[0,:].conj())                            
            Phi_d= np.einsum('jp,pj->j',self.Amh,np.dot(invRm,self.Am))                           
            pk= np.abs(Phi_d)**2
            pssp[i,:]= pk
        
        
        pssp_dBm= -10*np.log10(pssp)-10
        pssps_dBm= np.fft.fftshift(pssp_dBm,axes=1)

        return pssps_dBm


    def capon_method_dev(self,datain):

        Ncas= datain.shape[0]
        pssp= np.zeros((Ncas,self.Nfft))
        
        for i in range(Ncas):        
            psdx= self.stsminvar(datain[i,:],self.Nsen-1,1,self.Nfft)
            pssp[i,:]= psdx
            
        pssp_dBm= 10*np.log10(pssp)+10
        pssps_dBm= np.fft.fftshift(pssp_dBm,axes=1)

        return pssps_dBm

    def fft_method_dev(self,datain):
        
        pssp= np.fft.fft(datain,self.Nfft,axis=1)/self.Nfft
            
        pssp_dBm= 10*np.log10(np.abs(pssp)**2)+30
        pssps_dBm= np.fft.fftshift(pssp_dBm,axes=1)

        return pssps_dBm

    
    def myarburg(self,X, order, criteria=None):
        r"""Estimate the complex autoregressive parameters by the Burg algorithm.
        .. math:: x(n) = \sqrt{(v}) e(n) + \sum_{k=1}^{P+1} a(k) x(n-k)
        :param x:  Array of complex data samples (length N)
        :param order: Order of autoregressive process (0<order<N)
        :param criteria: select a criteria to automatically select the order
        :return:
            * A Array of complex autoregressive parameters A(1) to A(order). First
              value (unity) is not included !!
            * P Real variable representing driving noise variance (mean square
              of residual noise) from the whitening operation of the Burg
              filter.
            * reflection coefficients defining the filter of the model.
        .. plot::
            :width: 80%
            :include-source:
            from pylab import plot, log10, linspace, axis
            from spectrum import *
            AR, P, k = arburg(marple_data, 15)
            PSD = arma2psd(AR, sides='centerdc')
            plot(linspace(-0.5, 0.5, len(PSD)), 10*log10(PSD/max(PSD)))
            axis([-0.5,0.5,-60,0])
        .. note::
            1. no detrend. Should remove the mean trend to get PSD. Be careful if
               presence of large mean.
            2. If you don't know what the order value should be, choose the
               criterion='AKICc', which has the least bias and best
               resolution of model-selection criteria.
        .. note:: real and complex results double-checked versus octave using
            complex 64 samples stored in marple_data. It does not agree with Marple
            fortran routine but this is due to the simplex precision of complex
            data in fortran.
        :reference: [Marple]_ [octave]_
        """
        if order <= 0.:
            raise ValueError("order must be > 0")
    
        if order > len(X):
            raise ValueError("order must be less than length input - 2")
    
        x = np.array(X)
        N = len(x)
    
        # Initialisation
        # ------ rho, den
        rho = sum(abs(x)**2.) / float(N)  # Eq 8.21 [Marple]_
        den = rho * 2. * N
    
        # ---- criteria
        if criteria:
            from spectrum import Criteria
            crit = Criteria(name=criteria, N=N)
            crit.data = rho
            logging.debug('Step {}. old criteria={} new one={}.  rho={}'.format(
                    0, crit.old_data, crit.data, rho))
    
        #p =0
        a = np.zeros(0, dtype=complex)
        ref = np.zeros(0, dtype=complex)
        ef = x.astype(complex)
        eb = x.astype(complex)
        temp = 1.
        #   Main recursion
    
        for k in range(0, order):
    
            # calculate the next order reflection coefficient Eq 8.14 Marple
            num = sum([ef[j]*eb[j-1].conjugate() for j in range(k+1, N)])
            den = temp * den - abs(ef[k])**2 - abs(eb[N-1])**2
            kp = -2. * num / den #eq 8.14
    
            temp = 1. - abs(kp)**2.
            new_rho = temp * rho
    
            if criteria:
                logging.debug('Step {}. old criteria={} new one={}. rho={}'.format(
                    k+1, crit.old_data, crit.data, new_rho))
                #k+1 because order goes from 1 to P whereas k starts at 0.
                status = crit(rho=temp*rho, k=k+1)
                if status is False:
                    logging.debug('Stop criteria reached %s %s ' % (crit.data, crit.old_data))
                    break
            # this should be after the criteria
            rho = new_rho
            if rho <= 0:
                raise ValueError("Found a negative value (expected positive stricly) %s. Decrease the order" % rho)
    
            a.resize(a.size+1)
            a[k] = kp
            if k == 0:
                for j in range(N-1, k, -1):
                    save2 = ef[j]
                    ef[j] = save2 + kp * eb[j-1]          # Eq. (8.7)
                    eb[j] = eb[j-1] + kp.conjugate() *  save2
    
            else:
                # update the AR coeff
                khalf = (k+1)//2  # FIXME here khalf must be an integer
                for j in range(0, khalf):
                    ap = a[j] # previous value
                    a[j] = ap + kp * a[k-j-1].conjugate()      # Eq. (8.2)
                    if j != k-j-1:
                        a[k-j-1] = a[k-j-1] + kp * ap.conjugate()    # Eq. (8.2)
    
                # update the prediction error
                for j in range(N-1, k, -1):
                    save2 = ef[j]
                    ef[j] = save2 + kp * eb[j-1]          # Eq. (8.7)
                    eb[j] = eb[j-1] + kp.conjugate() *  save2
    
            # save the reflection coefficient
            ref.resize(ref.size+1)
            ref[k] = kp
    
        return a, rho, ref
    
    
    def stsminvar(self,X,order,sampling,NFFT):

        # Super-Fast Algorithm for Minimum Variance (Capon) Spectral Estimation, S. Lawrence Marple
        
        psi = np.zeros(NFFT, dtype=complex)
    
        # First, we need to compute the AR values (note that order-1)
        A, P, k = self.myarburg (X, order - 1)
    
        # add the order 0
        A = np.insert(A, 0, 1.+0j)
    
    
    
        # Compute the psi coefficients
        for K in range(0, order):
            SUM = 0.
            MK = order-K
    
            #  Correlate the autoregressive parameters
            for I in range(0, order - K):
                SUM = SUM + float(MK-2*I) * A[I].conjugate()*A[I+K]  # Eq. (12.25)
    
            SUM = SUM/P
            if K != 0:
                psi[NFFT-K] = SUM.conjugate()
            psi[K] = SUM
    
        # Compute FFT of denominator
        psi = np.fft.fft(psi, NFFT)
    
        #  Invert the psi terms at this point to get PSD values
        PSD = sampling / np.real(psi)
        
        return PSD
