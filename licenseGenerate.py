# -*- coding: utf-8 -*-
"""
Created on Tue Oct  1 10:24:44 2019

@author: Steradian Semi
"""
import uuid

from cryptography.hazmat import backends
from cryptography.hazmat.primitives import serialization

#from truepy import LicenseData, License

#password = '9c7bef206046';

print (hex(uuid.getnode()))

print ("The MAC address in formatted way is : ", end="") 
print (':'.join(['{:02x}'.format((uuid.getnode() >> ele) & 0xff) 
#for ele in range(0,8*6,8)][::-1])) 

# Load the certificate
with open('D:\\certificate.pem', 'rb') as f:
    certificate = f.read()

# Load the private key
with open('D:\\key.pem', 'rb') as f:
    key = serialization.load_pem_private_key(
        f.read(),
        password=b'steradian',
        backend=backends.default_backend())

# Issue the license
license = License.issue(
    certificate,
    key,
    license_data=LicenseData(
        '2019-09-01T00:00:00',
        '2025-10-01T00:00:00'))

# Store the license
with open('license.key', 'wb') as f:
    license.store(f, bytearray(password, 'utf-8'))