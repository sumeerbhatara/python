# -*- coding: utf-8 -*-
"""
Created on Tue Oct  1 17:57:29 2019

@author: Steradian Semi
"""

#import Crypto
#from Crypto.PublicKey import RSA
#from Crypto import Random
#import base64
#from cryptography.hazmat.primitives import serialization 
#from cryptography.hazmat.backends import default_backend  
#from cryptography.hazmat.primitives.asymmetric import rsa
#
#def rsakeys():  
#     length=4096  
#     privatekey = RSA.generate(length, Random.new().read)  
#     publickey = privatekey.publickey()  
#     return privatekey, publickey
#
#def encrypt(rsa_publickey,plain_text):
#     cipher_text=rsa_publickey.encrypt(plain_text,32)[0]
#     b64cipher=base64.b64encode(cipher_text)
#     return b64cipher
#
#def decrypt(rsa_privatekey,b64cipher):
#     decoded_ciphertext = base64.b64decode(b64cipher)
#     plaintext = rsa_privatekey.decrypt(decoded_ciphertext)
#     return plaintext
#
#def sign(privatekey,data):
#    return base64.b64encode(str((privatekey.sign(data,''))[0]).encode())
#
#def verify(publickey,data,sign):
#     return publickey.verify(data,(int(base64.b64decode(sign)),))
#
#encryptedpass = b'myverystrongpassword' 
#
##privatekey,publickey=rsakeys()
#
## Generate an RSA Keys  
#privatekey = rsa.generate_private_key(  
#        public_exponent=65537,  
#        key_size=2048,  
#        backend=default_backend()  
#    )  
#  
#publickey = privatekey.public_key()  
#
## Save the RSA key in PEM format  
#with open("rsakey.pem", "wb") as f:  
#    f.write(privatekey.private_bytes(  
#        encoding=serialization.Encoding.PEM,  
#        format=serialization.PrivateFormat.TraditionalOpenSSL,  
#        encryption_algorithm=serialization.BestAvailableEncryption(encryptedpass),  
#    )  
#    )  
#  
## Save the Public key in PEM format  
#with open("rsapub.pem", "wb") as f:  
#    f.write(publickey.public_bytes(  
#        encoding=serialization.Encoding.PEM,  
#        format=serialization.PublicFormat.SubjectPublicKeyInfo,  
#    )  
#)

#macId = b'9828a62ca7a8'
#
#lic = sign(privatekey, macId)
#
#with open('license.key', 'w') as f:
#    f.write(str(lic));

from Crypto.PublicKey import RSA  
from Crypto.Util import asn1  
from base64 import b64decode  
  
#Export RSA public/private KEY in PEM format  
key = RSA.generate(2048)  
privKey = key.exportKey('PEM')  
pubKey =  key.publickey().exportKey('PEM')  

#save PEM key into the file  
with open('rsakey.pem', 'wb') as file:  
    file.write(privKey)
  
with open('rsapub.pem', 'wb') as file:  
    file.write(pubKey)



