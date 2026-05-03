# -*- coding: utf-8 -*-
"""
Created on Tue Oct  1 18:37:54 2019

@author: Steradian Semi
"""

#from cryptography.hazmat.backends import default_backend  
#from cryptography.hazmat.primitives.asymmetric import padding  
#from cryptography.hazmat.primitives import hashes  
#from cryptography.hazmat.primitives.serialization import load_pem_private_key  
#from cryptography.hazmat.primitives.serialization import load_pem_public_key  
#  
#encryptedpass = b'myverystrongpassword'
#plaintextMessage = b'Hello 8gwifi.org'
#  
#alicePrivKey = load_pem_private_key(open('rsakey.pem', 'rb').read(),encryptedpass,default_backend())  
#  
#sig = alicePrivKey.sign(  
#    plaintextMessage,  
#    padding.PSS(  
#        mgf=padding.MGF1(algorithm=hashes.SHA256()),  
#        salt_length=padding.PSS.MAX_LENGTH,  
#    ),  
#    hashes.SHA256()  
#)
#
#alicePubKey = load_pem_public_key(open('rsapub.pem', 'rb').read(),default_backend())  
#ciphertext = alicePubKey.verify(  
#    sig,  
#    plaintextMessage,  
#    padding.PSS(  
#            mgf=padding.MGF1(algorithm=hashes.SHA256()),  
#            salt_length=padding.PSS.MAX_LENGTH,  
#    ),  
#    hashes.SHA256()  
#)

from Crypto.PublicKey import RSA  
from Crypto.Signature import PKCS1_PSS as PKCS  
from Crypto.Hash import SHA
from Crypto.Hash import SHA256 
  
macId = b'9c7bef206046' 
  
f = open('rsakey.pem', 'rb')
f1 = open('rsapub.pem', 'rb')
  
key = RSA.importKey(f.read())
pubKey = RSA.importKey(f1.read())
  
#RSA Signature Generation  
h = SHA.new()
h.update(macId)
signer = PKCS.new(key)
signature = signer.sign(h)

with open('license.key', 'wb') as file:
    file.write(signature)
    
#At the receiver side, verification can be done like using the public part of the RSA key:  
#RSA Signature Verification  
h = SHA.new()
h.update(macId)
verifier = PKCS.new(pubKey)

try:
    verifier.verify(h, signature)
    print("The signature is authentic.")
except (ValueError, TypeError):
    print("The signature is not authentic.")

