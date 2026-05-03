def OMP(A, bvec, num_iters, tol=1e-1):
  n, m = A.shape
  #x = scipy.sparse.csc_matrix((m, 1), dtype=np.float) # all zeros sparse vector
  x = np.zeros(m)
  xall = np.zeros((m, num_iters))
  resall = np.zeros(num_iters)
  res = bvec - np.dot(A,x[:,None])      # residual
  support = [];     # empty set to begin with
  for k in range(num_iters):
      # choose the column of A that best describe the residual in terms of inner product
      next_atom = np.argmax(np.abs(np.dot(A.conj().T,res)))
      # add column to the set
      support.append(next_atom) 
      # obtain LS soln of x based on updated S
      A_s = A[:, support]
      x_coeff = np.dot(scipy.linalg.pinv(A_s),bvec)
      x[support] = np.real(x_coeff[:,0])
      x[x<0] = 0 # constrain te solution to have positive coefficient
      # update residual
      res = bvec - np.dot(A,x[:,None])
      #### for record keeping
      print(k, np.linalg.norm(res))
      xall[:,k] = x
      resall[k] = np.linalg.norm(res)
      if np.linalg.norm(res) <= tol:
          break
  return x, xall, resall 
  