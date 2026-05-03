# -*- coding: utf-8 -*-
"""
Created on Thu Sep  5 12:47:53 2019

@author: User
"""

import sys
sys.path.append("..")
from pylibs import sts_beamformer


foldname='D:\\waymo_pstability\\' # with break
#foldname='D:\\waymo_pstability\\Thu_Sep_5_16_18_22_2019\\' # without break

#sts_beamformer.plot_phasemag_stability_with_breaks(foldname)
#sts_beamformer.plot_phasemag_stability(foldname)
#sts_beamformer.plot_phasemag_stability_lite(foldname) # lite version which gives histogram only
sts_beamformer.plot_phasemag_stability_lite_with_breaks(foldname) # lite version which gives histogram only for breaks
            