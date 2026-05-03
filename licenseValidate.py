# -*- coding: utf-8 -*-
"""
Created on Tue Oct  1 10:26:31 2019

@author: Steradian Semi
"""
import uuid
import sys

from truepy import License

print (hex(uuid.getnode()))
macId = str(hex(uuid.getnode()));
#password = macId[2:];
password = '9c7bef206046';

#print('MAC ID = {}'.format(macId));
#print('Password is {}'.format(macId[2:]));

# Load the certificate
try:
    with open('D:\\certificate.pem', 'rb') as f:
        certificate = f.read()
except:
    print('Could not find certificate file');
    sys.exit();

# Load the license
try:
    with open('license.key', 'rb') as f:
        try:
            license = License.load(f, bytearray(password, 'utf-8'))
        except:
            print('Invalid license');
            sys.exit();
except:
    print('Could not find license file');
    sys.exit();

# Verify the license; this will raise License.InvalidSignatureException if
# the signature is incorrect
try:
    license.verify(certificate)
except:
    print('Invalid license file');
    sys.exit();

print("Hello World");

