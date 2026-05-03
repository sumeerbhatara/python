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

Created on Thu Dec 17 13:00:18 2020

@author: gireeshr
"""


"""
This code models delta-sigma converter with the following over parameters.

Input: variable "u"
Output: 3 levels (2 bits) - variable "v"

"""

# =============================================================================
# Simulate DT DS ADC
# =============================================================================

import numpy as np
import matplotlib.pyplot as plt



# Define quantizer
def quantize(data, levels, scaling):

    # Define DAC levels
    bins = np.arange(-1, 1+2/levels, 2/(levels-1))

    # Define ADC levels
    threshold = (bins + 1/(levels-1)) * scaling

    # Generate quatized DAC output
    if data >= np.max(threshold):
        q = np.max(bins)
    elif data <= np.min(threshold):
        q = np.min(bins)
    else:
        q = bins[np.digitize(data, threshold)]

    return q


# Define quantizer
def adc_model(u):
    N = np.size(u)
    time = np.arange(N)  # Generate time stamps
    levels = 3  # Quantizer levels
    scaling = 1  # Quantizer scaling
    # Initialize outputs
    e = np.zeros(N).astype(float)  # Error (input - output)
    ys = np.zeros(N).astype(float)  # Summer
    v = np.zeros(N).astype(float)  # Quantized output
    
    # Load ntf in zk form
    ntf = np.load("ntf.npy", allow_pickle=True)
    # Convert ntf to polinomials
    ntfnum = np.real(np.poly(ntf[0]))
    ntfden = np.real(np.poly(ntf[1]))
    ntfnum = np.array([ 1.        , -2.99743034,  2.99743034, -1.        ])
    ntfden = np.array([ 1.        , -1.96266636,  1.39473374, -0.34545912])
    
    # Compute LTF[z] = 1/NTF[z] - 1
    ltfnum = ntfden[1:] - ntfnum[1:]  # First term would be zero
    ltfden = ntfnum
    order = len(ltfnum)
    
    for ii, t in enumerate(time):
    
        e[ii] = u[ii] - v[ii-1]
        for n in range(order):
    
            # Direct form I implementation
            ys[ii] = ys[ii] + e[ii-n] * ltfnum[n] - ys[ii-n-1] * ltfden[n+1]
    
            # Quantize the summer output
            v[ii] = quantize(ys[ii], levels, scaling)
    return v
