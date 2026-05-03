# -*- coding: utf-8 -*-
"""
Created on Thu Oct  3 10:31:13 2019

@author: Steradian Semi
"""

#import Crypto.Hash.MD5 as MD5
from Crypto.Hash import SHA256
import Crypto.PublicKey.RSA as RSA
#import os

plaintext = b'The rain in Spain falls mainly on the Plain'

# Here is a hash of the message
#hash = MD5.new(plaintext).digest()
hash = SHA256.new(plaintext).digest()
print(repr(hash))
# '\xb1./J\xa883\x974\xa4\xac\x1e\x1b!\xc8\x11'

# Generates a fresh public/private key pair
#key = RSA.generate(2048, os.urandom)

K = ''

f = open('rsakey.pem', 'rb')  
f1 = open('rsapub.pem', 'rb')  
  
key = RSA.importKey(f.read())  
pubKey = RSA.importKey(f1.read())

# You sign the hash
signature = key.sign(hash, K)
print(len(signature), RSA.__name__)
# (1, 'Crypto.PublicKey.RSA')
# (2, 'Crypto.PublicKey.DSA')
# (2, 'Crypto.PublicKey.ElGamal')

# You share pubkey with Friend
#pubkey = key.publickey()

# You send message (plaintext) and signature to Friend.
# Friend knows how to compute hash.
# Friend verifies the message came from you this way:
assert pubKey.verify(hash, signature)

# A different hash should not pass the test.
assert not pubKey.verify(hash[:-1], signature)