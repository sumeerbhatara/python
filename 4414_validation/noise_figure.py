"""
Created on Mon Nov 11 14:30:30 2019

@author: User
"""

import sys
import numpy as np
import matplotlib.pyplot as plt
import scipy.signal as sps
from matplotlib import rcParams
rcParams['font.family'] = 'sans-serif'
rcParams['font.sans-serif'] = 'Arial'


def load_json_setting_with_inputfile(fname):

    f = open(fname, 'r')
    data = f.read()
    f.close()

    entry_defaults = eval(data)

    return entry_defaults

##############################################################
# User setting
##############################################################
fpath= 'Z:\\users\\sumeer\\ReleaseBins\\4414_2p0\\NoiseFigureData\\'

foldname = ['Fri_Oct_9_18_14_34_2020_Hot_Gain_01/',
            'Fri_Oct_9_18_14_34_2020_Cold_Gain_01/',
            'Fri_Oct_9_18_39_38_2020_NoiseFloor_Gain_01/']

inputFreq = np.arange(75, 76, 1)
numFrames = 20
rfgainStep = 1
ifgainStep = 1

ENR = np.array([12.9, 13.4, 13.1, 13.7, 12.5, 13.1, 13.5, 13.5])

Ncases= len(inputFreq)

mylegend = [str(x) for x in inputFreq]

nSamples = 1024
nFrames = 20
nFreqs = 1


def process_noiseForSingleFreq(folder, nSamples, startFrame, nFrames):
    """Processes a single frequency across frames.

    Parameters
    ----------
    param1 : string
        Folder name
    param2 : int
        Number of time domain samples per ramp
    param2 : int
        Starting frame number
    param3 : int
        Number of frames

    Returns
    -------
    float
        Mean noise across all ramps and all frames

    """
    data_acc = np.zeros((nSamples, 1), dtype='float32')

    for iframe in np.arange(startFrame, startFrame + nFrames, 1):

        datat = np.load(fpath + folder + 'raw_data/Radar_Data_Sel_td_' +
                        str(iframe) + '.npy')  # samples, RX, TX, Ramps/TX)

        datat_w = datat * np.hanning(datat.shape[0])[:, None, None, None]

        data = (np.fft.fft(datat_w[:, 0, :, :]*1/32768, axis=0))/1024

        dataw = np.fft.fftshift(data, axes=0)

        data_acc = data_acc + np.sum(np.abs(dataw)**2, axis=2)

    data_mean_across_frames = data_acc/nFrames

    return data_mean_across_frames



def process_data(frameNum):
    """Processes a single frame of data for hot, cold and noise floor.

    Parameters
    ----------
    param1 : int
        Frame number to process

    Returns
    -------
    float32
        nSamples x 3 array

        ch_floor[:,0]   Hot noise
        ch_floor[:,0]   Cold noise
        ch_floor[:,2]   ADC noise floor

    """
    ch_floor = np.zeros((3, nSamples), dtype='float32')

    for i in np.arange(0, 3, 1):

        noise = process_noiseForSingleFreq(foldname[i], nSamples, 0, nFrames)

        ch_floor[i, :] = noise.squeeze()

    return ch_floor



def noise_figure_calc():

    nf_floor = np.zeros((Ncases, 3, nSamples), dtype='float32')

    xaxis = np.arange(nSamples) - nSamples/2

    for freqIndex in np.arange(0, nFreqs, 1):

        nf_floor[freqIndex, :, :] = process_data(freqIndex)

        plt.figure(freqIndex)
        fig = plt.gcf()
        plt.tight_layout()

        hot_cal = nf_floor[:, 0, :] - nf_floor[:, 2, :]
        cold_cal = nf_floor[:, 1, :] - nf_floor[:, 2, :]

        Y = (hot_cal/cold_cal) - 1

        Y[np.where(Y < 0)] = 0.01

        NF = 10*np.log10(10**(ENR[freqIndex]/10)/Y) - 3.5

        ax1 = fig.add_subplot(2, 1, 1)
        ax2 = fig.add_subplot(2, 1, 2)

        ax1.plot(xaxis, 10*np.log10(nf_floor[freqIndex, 0, :]) + 10)
        ax1.plot(xaxis, 10*np.log10(nf_floor[freqIndex, 1, :]) + 10)
        ax1.plot(xaxis, 10*np.log10(nf_floor[freqIndex, 2, :]) + 10)
        ax1.legend(['hot', 'cold', 'noise_floor'])
        ax1.grid(True)

        ax2.plot(xaxis, NF.T)
        ax2.legend(['noise_figure'])

        ax2.grid(True)

    return nf_floor



if __name__ == "__main__":

    sys.path.append("..")
    json_fname = fpath + foldname[0] + 'ui_defaults.json'

    entry_defaults = load_json_setting_with_inputfile(json_fname)

    nf_floor = noise_figure_calc()


# # data = np.load(fpath + foldname[0] + 'raw_data\\Radar_Data_Sel_td_' + str(iframe) + '.npy')
# NF_fr = np.zeros(((Ncases),1),dtype='float32')
# for i in range(Ncases):
#     data_acc = np.zeros((2*entry_defaults['Nsamp'],1),dtype='float32')
#     for iframe in np.arange(i*numFrames,(i+1)*numFrames, 1):
#         #print('Reading frame ' + foldname[0] + ' Frame ' + str(iframe+1))
#         datat = np.load(fpath + foldname[0] + 'raw_data/Radar_Data_Sel_td_' + str(iframe) + '.npy') # samples, RX, TX, Ramps/TX)
#    #     datat1 = datat1*1.8/32767
#         datat_w = datat*2*np.hanning(datat.shape[0])[:,None,None,None]
#         #datat_w = datat*2*win[:,None,None,None]
#         data = (np.fft.fft(datat_w[:,0,:,:]*1/32768,axis=0))/1024
#         dataw =  np.fft.fftshift(data, axes=0)
#         #data = np.fft.fft(datat,axis=0)
#         #data_acc = data_acc + np.mean(np.abs(data)**2,axis=(1,2,3)).astype('float32')
#         data_acc = data_acc + np.sum(np.abs(dataw)**2,axis=(2)).astype('float32')
#     data_mean_across_frames = data_acc/numFrames
#     #    data_mean_across_frames = data_acc[:,2]/numFrames
#     ch_floor[i,0,:] = data_mean_across_frames.squeeze()

#     data_acc = np.zeros((2*entry_defaults['Nsamp'],1),dtype='float32')
#     for iframe in np.arange(i*numFrames,(i+1)*numFrames, 1):
#         #print('Reading frame ' + foldname[1] + ' Frame ' + str(iframe+1))
#         datat = np.load(fpath + foldname[1] + 'raw_data/Radar_Data_Sel_td_' + str(iframe) + '.npy') # samples, RX, TX, Ramps/TX)
#   #      datat1 = datat1*1.8/32767
#         datat_w = datat*2*np.hanning(datat.shape[0])[:,None,None,None]
#         #datat_w = datat*2*win[:,None,None,None]
#         data = (np.fft.fft(datat_w[:,0,:,:]*1/32768,axis=0))/1024
#         dataw =  np.fft.fftshift(data, axes=0)
#         #data = np.fft.fft(datat,axis=0)
#        # data_acc = data_acc + np.mean(np.abs(data)**2,axis=(1,2,3)).astype('float32')
#         data_acc = data_acc + np.sum(np.abs(dataw)**2,axis=(2)).astype('float32')
#     data_mean_across_frames = data_acc/numFrames

#     ch_floor[i,1,:] = data_mean_across_frames.squeeze()

#     data_acc = np.zeros((2*entry_defaults['Nsamp'], 1),dtype='float32')

#     for iframe in  np.arange(i*numFrames,(i+1)*numFrames, 1):

#         datat = np.load(fpath + foldname[2] + 'raw_data/Radar_Data_Sel_td_' + str(iframe) + '.npy') # samples, RX, TX, Ramps/TX)

#         datat_w = datat*2*np.hanning(datat.shape[0])[:,None,None,None]

#         data = (np.fft.fft(datat_w[:,0,:,:]*1/32768,axis=0))/1024

#         dataw =  np.fft.fftshift(data, axes=0)

#         data_acc = data_acc + np.sum(np.abs(data)**2,axis=(2)).astype('float32')

#     data_mean_across_frames = data_acc/numFrames

#     ch_floor[i,2,:] = data_mean_across_frames.squeeze()

# plt.close('all')

# for i in range(Ncases):
#     #ch_floor_ffts = np.fft.fftshift(ch_floor, axes=2)
#     #ch_floor_ffts = ch_floor/(32767/1.8)
#     #ch_floor_ffts = ch_floor
#     ch_floor_ffts_dBm = 10*np.log10(ch_floor)+10
#     #hot_cal = ch_floor_ffts[:,0,:] - ch_floor_ffts[:,2,:]
#     hot_cal = ch_floor[:,0,:] - ch_floor[:,2,:]
#     #cold_cal = ch_floor_ffts[:,1,:] - ch_floor_ffts[:,2,:]
#     cold_cal = ch_floor[:,1,:] - ch_floor[:,2,:]
#     Y = (hot_cal/cold_cal) - 1
#     Y[np.where(Y<0)] = 0.01
#     NF = 10*np.log10(10**(ENR[i]/10)/(Y)) - 3.5
#   #  NF_mean[i] = np.mean(NF[i,714:])
#     NF_fr[i] = np.mean(NF[i,714:])
#     print(NF_fr[i])
#     plt.figure()
#     ax1=plt.subplot(2, 1, 1)
#     plt.plot(Rbinaxis,ch_floor_ffts_dBm[i,0,:].T)
#     plt.plot(Rbinaxis,ch_floor_ffts_dBm[i,1,:].T)
#     plt.plot(Rbinaxis,ch_floor_ffts_dBm[i,2,:].T)
#     plt.axis([-entry_defaults['Nsamp'],+entry_defaults['Nsamp'],-90,20])
#     plt.legend(['hot', 'cold', 'adc_noisefloor'])
#     plt.title('Hot and cold noise floor for ' + mylegend[i] + ' GHz ' + 'gainstep: ' + str(rfgainStep) + ',' + str(ifgainStep))
#     plt.grid(True)

#     ax1=plt.subplot(2, 1, 2)
#     plt.plot(Rbinaxis,NF[i,:])
# #    plt.plot(Rbinaxis,NF_mean[i])
#     plt.legend('Noise figure_' + mylegend[i] + '_GHz ' + 'gainstep ' + str(rfgainStep)+','+ str(ifgainStep))
#     plt.grid(True)
#     plt.show()
#for ii in range(Ncases):
    #NF_fr = np.mean(NF[i,714:])
   # print(NF_fr[ii])
#print(NF_fr)




