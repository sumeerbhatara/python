# -*- coding: utf-8 -*-
"""
Created on Wed Oct  2 12:19:38 2019

@author: Steradian Semi
"""
from Crypto.PublicKey import RSA  
from Crypto.Signature import PKCS1_PSS as PKCS  
from Crypto.Hash import SHA  
from base64 import b64decode

import uuid
import sys
import numpy as np
import matplotlib.pyplot as plt
import netifaces as nif

#print (hex(uuid.getnode()))
macId = str(hex(uuid.getnode()));
macId = macId[2:].lower();
password = macId[2:];
#password = '185680a6bd3a';

f = open("license.key","rb")
signature = f.read();
f.close();

#pub = 'MIIBIjANBgkqhkiG9w0BAQEFAAOCAQ8AMIIBCgKCAQEAnSa3nJxMmfLho1D3RQ5YSw8UHwjnpByQX64NKaDtxL18VDP3qWx9wt0Rx4WLYCQeJfmYtSGRvajZjyaxm+bMu0bckTsWcGMhiU+KtcerzNac3e2E1XMYYeWxzyOdufPDm5sI9yukMH3Vx1MT9BAGyWWVi8wfwQYtjnavZ/vxuDqcaCaxRdbiutdNjifDRbMIuuo1JlXOFyehd7HX4YakWH8WFPi9xQ8zwIkWTZkJQlnh2DMWKzXeERy8Fp2FeokaexhASjhnsGuTk+9pK/JXBOfyrd6t21N3YjNsFgOr0cWGXNKEcO2BaeYfiKkaLbNyXQVwpUkMYXajG1pgtVTX4wIDAQAB';
pub = 'MIGfMA0GCSqGSIb3DQEBAQUAA4GNADCBiQKBgQDS3zKbJq3JxUlElI5TMVmVUi2gUvyEOsBbzYhHZgZZ+6ppo7cA+zcGm8jFw0qhY9S3QT/JSrMcXPLVmyySpO07zA+zc7Y9v/ymUQ/aR6qKFOjq6XCNUV1P+R6/XeHfgXIKPXo98bK/0soSfxTFyHv8taBjtYKZxhVA4fnA11k4EQIDAQAB'

keyDER = b64decode(pub)
pubKey = RSA.importKey(keyDER);

licenseValid = 0;

for i in nif.interfaces():
    addrs = nif.ifaddresses(i)
    try:
        if_mac = addrs[nif.AF_LINK][0]['addr']
        if_ip = addrs[nif.AF_INET][0]['addr']
        
        print('Trying MAC ID {} and IP {}'.format(if_mac, if_ip));

        macId = if_mac.replace(':', '').lower();
        
        if (macId == ''):
            next;

        #At the receiver side, verification can be done like using the public part of the RSA key:  
        #RSA Signature Verification  
        h = SHA.new()
        h.update(bytearray(macId, 'utf-8'))
        verifier = PKCS.new(pubKey)
        if verifier.verify(h, signature):
            licenseValid = 1;
            print('License is validated with MAC ID {}'.format(if_mac));
            break;     
    except:
        #IndexError, KeyError: #ignore ifaces that dont have MAC or IP
        if_mac = if_ip = None
        #if if_ip == ip:
        #    return if_mac
    #return None

if (licenseValid == 0):
    print("License is invalid");
    sys.exit();
    
x = np.arange(10);
y = x**2;

plt.plot(x, y)
