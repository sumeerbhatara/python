# -*- coding: utf-8 -*-
"""
Created on Thu Oct 17 14:56:22 2019

@author: User
"""

import sys

sys.path.append("..")
import numpy as np
import pandas as pd

def compute_basic_stats(data):

    p90= np.percentile(data,90)
    p10= np.percentile(data,10)
    pdelta9010= p90-p10
    pmin= np.amin(data)
    pmax= np.amax(data)
    pmax2min= pmax-pmin
    pmedian= np.median(data)
        
    retlist= [p90,p10,pdelta9010,pmin,pmax,pmax2min,pmedian]
    
    return retlist


def dump_basicviewer_masterdata(entry_defaults,rminmax,data_sliced_dBm,xff):
    
    dataset= pd.DataFrame(rminmax, columns = ['Frame No', 'Min Channel Power (dBm)' , 'Min Channel Power (dBm)'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='FrameStab', index=False)

    dataset= pd.DataFrame(data_sliced_dBm.flatten(), columns = ['Channel Power (dBm)'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='PowerBoreSight', index=False)

#   Signal calculations
        
    retlist= compute_basic_stats(data_sliced_dBm)
    
    datastatsig= np.array(retlist)

#   Noise calculations

    Powendranges= np.abs(xff[-50:,:,:])**2
    
    noisePwr= 10*np.log10(np.mean(Powendranges))+10

    retlist= compute_basic_stats(noisePwr)
    
    datastatnoi= np.array(retlist)
    
    datastat= np.vstack((datastatsig,datastatnoi,datastatsig-datastatnoi)).T

    dataset= pd.DataFrame(datastat, columns = [' Power (dBm)',' Noise (dBm)','Channel S/N (dBc)'], index=['90 percentile', '10 percentile', '90p-10p' , 'Min' , 'Max' , 'Max-Min', 'Median'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='SignalNoiseStats', index=True)
                
    return


def dump_binshift_masterdata(entry_defaults,bin_shiftn):

    dataset= pd.DataFrame(bin_shiftn, columns = ['Bin Shift (integer)'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='BinShift', index=True)

    retlist= compute_basic_stats(bin_shiftn)

    dataset= pd.DataFrame(retlist, columns = ['Bin Shift'], index=['90 percentile', '10 percentile', '90p-10p' , 'Min' , 'Max' , 'Max-Min', 'Median'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='BinShiftStats', index=True)    

    return


def dump_quickcal_masterdata(entry_defaults,quick_cal_mat_flatn,quick_cal_mat_flat):

    dmag= 20*np.log10(np.abs(quick_cal_mat_flat))+10
    
    dmagn= dmag-np.amax(dmag)
    dmagp= np.rad2deg(np.angle(quick_cal_mat_flatn))
    
    data= np.vstack((quick_cal_mat_flatn.real,quick_cal_mat_flatn.imag,dmagn,dmagp)).T
    
    dataset= pd.DataFrame(data, columns = ['Real','Imag','Mag (dBm)','Phase (Degrees)'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='BSCal', index=True)

    return


def dump_timedomain_masterdata(entry_defaults,xft_uox):

    data= np.abs(np.hstack((xft_uox.real,xft_uox.imag)))
    
    dmax= np.amax(data,axis=0)

    retlist= compute_basic_stats(dmax)

    dataset= pd.DataFrame(retlist, columns = ['Time Values'], index=['90 percentile', '10 percentile', '90p-10p' , 'Min' , 'Max' , 'Max-Min', 'Median'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='TimeDomainStats', index=True)    
        

    return 


def dump_aoatest_masterdata(entry_defaults,spectra_fft_all,aaxis):
    
    data= np.hstack((aaxis[:,None],spectra_fft_all))

    dataset= pd.DataFrame(data, columns = ['Angle (degress)','FFT (dBc)','Spectral Estimator (dBc)'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='AoA1D', index=False) 

    return


def dump_snrrspurs_masterdata(entry_defaults,data_nc_dBm,Range_spurs_snr_data,snandsnr):

    rinx= np.arange(data_nc_dBm.size)
    
    data= np.vstack((rinx,data_nc_dBm)).T
    
    dataset= pd.DataFrame(data, columns = ['Range Index','dBm'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='MeanRangeFFT', index=False)

    dataset= pd.DataFrame(Range_spurs_snr_data, columns = ['Spur Index','dBm'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='RangeSpurLoc', index=True)

    dataset= pd.DataFrame(snandsnr, columns = ['dBm/dBc'],index=['Signal','Noise','SNR'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='SNR', index=True)

    return


def dump_snrrspurs_masterdata_beta(entry_defaults,extrdata):

#extrdata= [RangeSpectrum_dBm(0),RDSpurTableu(1),RDSpurTablei(2),MAXsig(3),Pnoi_dBm(4),SNRframe(5),SNRramp(6),Psig_dBm(7)]

    dataset= pd.DataFrame(extrdata[0], columns = ['Channel Power (dBm)'])
    
    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='TypRange0Dop', index=True)
        
    snrstats= np.array(extrdata[3:7])
    
    dataset= pd.DataFrame(snrstats[None,:], columns = ['MAX signal (dBm)','Noise floor (dBm)','Frame SNR (dBc)','Ramp SNR (dBc)'])
    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='SNRsummary', index=False)

#    dataset= pd.DataFrame(extrdata[7], columns = ['Channel (dBm)'],index=entry_defaults['txrxsel_iterlist'])
    dataset= pd.DataFrame(extrdata[7], columns = ['Channel (dBm)'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='PerChannelPower', index=True)

    dataset= pd.DataFrame(extrdata[1], columns = ['Range Index','Doppler Index','SNR (dBc)'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='RDPeaksUnion', index=True)

    dataset= pd.DataFrame(extrdata[2], columns = ['Range Index','Doppler Index','SNR (dBc)'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='RDPeaksIntersection', index=True)
    
    return


def dump_calacrossaoa_masterdata(entry_defaults,Azang,data,target,SLL16,SLL32,angest_small,angest_large):

    consol_bf_results= np.hstack((Azang[:,None],data,target,SLL16[:,None],SLL32[:,None]))

    dataset= pd.DataFrame(consol_bf_results, columns = ['Azimuth (Degrees)' , 'BW az ULA1 (Degrees)', 'BW az ULA2 (Degrees)' , 'Ideal BW az ULA1 (Degrees)', 'Ideal BW az ULA2 (Degrees)', 'SLL az ULA1 (dBc)','SLL az ULA2 (dBc)'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='BeamFormer', index=False)

    consol_bf_results= np.vstack((Azang,np.median(angest_small,axis=1),np.median(angest_large,axis=1))).T

    dataset= pd.DataFrame(consol_bf_results, columns = ['Azimuth (Degrees)','Azimuth Est Small Array (Degrees)','Azimuth Est Large Array (Degrees)'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='AzAoA', index=True)

    return


def dump_radarmodepat_masterdata(entry_defaults,Azlist,Ellist,Amat_average,Amat_tx,Amat_rx,Naz,Nel,txlabels,rxlabels):
    
    data_az= np.hstack((Azlist[:,None],Amat_average[:,Nel//2][:,None],Amat_tx[:,Nel//2,:],Amat_rx[:,Nel//2,:]))
    data_el= np.hstack((Ellist[:,None],Amat_average[Naz//2,:][:,None],Amat_tx[Naz//2,:,:],Amat_rx[Naz//2,:,:]))

    dataset= pd.DataFrame(data_az, columns= ['Azimuth (Degrees)','Average (dB)']+txlabels+rxlabels )

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='RdrPatAlongAz', index=False)

    dataset= pd.DataFrame(data_el, columns= ['Elevation (Degrees)','Average (dB)']+txlabels+rxlabels )

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='RdrPatAlongEl', index=False)
        
    return


def dump_txmodepatvar_masterdata(entry_defaults,pmax,labelx):

    dataset= pd.DataFrame(pmax, columns= ['Max (dB)'], index=labelx )

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='TXPatMax', index=True)
        
    return


def dump_txmodepatandbwbc_masterdata(entry_defaults,BWaz,BCaz,BWel,BCel,patno,Naz,Nel,Azlist,Ellist,labelx):

    data= np.vstack((BWaz,BCaz,BWel,BCel)).T    

    dataset= pd.DataFrame(data, columns= ['Beam Width (6dBc) Az (deg)','Beam Center Az (deg)','Beam Width (6dBc) El (deg)','Beam Center El (deg)'], index=labelx )

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='TXPatBeamStats', index=True)

    Azpat= np.hstack((Azlist[:,None],patno[Nel//2,:,:]))
    dataset= pd.DataFrame(Azpat, columns=['Az Angle (Degrees)']+labelx )

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='TXPatAz', index=False)

    Elpat= np.hstack((Ellist[:,None],patno[:,Naz//2,:]))
    dataset= pd.DataFrame(Elpat, columns=['El Angle (Degrees)']+labelx )

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='TXPatEl', index=False)
            
    return


def dump_stability_masterdata(entry_defaults,mag_dBm_t0,pha_deg_t0,mag_dBm_perramp,pha_deg_ramp,allhist,summary_dict):

    dict_values= np.array(list(summary_dict.values()))
    dict_keys= list(summary_dict.keys())

    dataset= pd.DataFrame(dict_values, columns = ['Values'], index=dict_keys)

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='StabilitySummary', index=True)
    
    long_term_data= np.vstack((mag_dBm_t0,pha_deg_t0)).T
    short_term_data= np.vstack((mag_dBm_perramp,pha_deg_ramp)).T

    dataset= pd.DataFrame(long_term_data, columns= ['Mag Median (dBc)','Phase Median (degrees)'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='StabLong', index=True)

    dataset= pd.DataFrame(short_term_data, columns= ['Mag Median (dBc)','Phase Median (degrees)'])

    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='StabShort', index=True)

#    allhist=[histpt0, bin_edgespt0,
#    histmt0, bin_edgesmt0,
#    histpfr, bin_edgespfr,
#    histmfr, bin_edgesmfr]
    
    data= np.vstack((allhist[1][1:],allhist[0])).T
    dataset= pd.DataFrame(data, columns= ['Phase Bins(deg)','Rel. Freq.'])
    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='HistPhaseFrames', index=False)

    data= np.vstack((allhist[3][1:],allhist[2])).T
    dataset= pd.DataFrame(data, columns= ['Mag Bins(dB)','Rel. Freq.'])
    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='HistMagFrames', index=False)

    data= np.vstack((allhist[5][1:],allhist[4])).T
    dataset= pd.DataFrame(data, columns= ['Phase Bins(deg)','Rel. Freq.'])
    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='HistPhaseRamps', index=False)

    data= np.vstack((allhist[7][1:],allhist[6])).T
    dataset= pd.DataFrame(data, columns= ['Mag Bins(dB)','Rel. Freq.'])
    with pd.ExcelWriter(entry_defaults['pMasterxls'], mode='a',engine="openpyxl") as writer:
        dataset.to_excel(writer, sheet_name='HistMagRamps', index=False)
    
    return