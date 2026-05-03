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

Input: variable "vq"
Output: 2 levels (1 bits) - variable "y1bq"

"""

import matplotlib.pyplot as plt
import numpy as np


# Functions

def dac_model(vq):
    n = np.size(vq)
    na = 3  # Interpolation factor
    nb = 2  # Interpolation factor
    # First stage - 3b quantized
    va = np.repeat(vq, na)  # Interpolate input
    pa = 3  # Number of MSB bits to be extracted
    y1a = np.zeros(na * n).astype(float)  # Summer at the input
    y1aq = np.zeros(na * n).astype(float)   # DAC 3b OUTPUT
    ea = np.zeros(na * n).astype(float)  # Quantization error
    ta = np.arange(na * n)  # Time series for interpolation by factor na
    
    for i in ta:
        y1a[i] = va[i] + 2*ea[i-1] - ea[i-2]  # Input + (1-H(z)) * Error
        y1aq[i] = quantizer(y1a[i], 2**pa, 1)  # Quantizer
        ea[i] = y1a[i] - y1aq[i]  # Quantization error
    
    
    # Second stage - 1b quantized
    vb = np.repeat(y1aq, nb)  # Interpolate input and scale by 3 bits
    pb = 1  # Number of MSB bits to be extracted
    y1b = np.zeros(na * nb * n).astype(float)  # Summer at the input
    y1bq = np.zeros(na * nb * n).astype(float)  # DAC 1b OUTPUT
    eb = np.zeros(na * nb * n).astype(float)  # Quantization error
    hzc = np.zeros(na * nb * n).astype(float)  # Limiter o/p
    tb = np.arange(na * nb * n)  # Time series for interpolation by factor nb
    
    for i in tb:
        hzc[i] = 2*eb[i-1] - eb[i-2]  # (1-H(z)) * Error
        y1b[i] = (vb[i] + hzc[i])  # Input + (1-H(z)) * Error
        y1bq[i] = quantizer(y1b[i], 2**pb, 1)  # Quantizer
        eb[i] = y1b[i] - y1bq[i]  # Quantization error
        
    return y1bq



# Quantizer
def quantizer(data, levels, scaling):

    # Define DAC output levels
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

    
