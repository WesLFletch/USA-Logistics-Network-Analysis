# Given (un)directed (weighted) adjacency matrix, perform the re-allocation method using
# a node partition. Returns estimated post-segmentation reallocation estimation matrix
# (Bhat) and the per-segment offsets (lambdas) for use in later extensions (e.g.
# assessments of friction due to segmentation).
estimate_reallocation = function(A,       # n by n (un)directed weighted adjacency matrix
                                 alpha,   # scalar in [0,1] (arbitrary if undirected)
                                 segments # list of vectors that partition 1:n
                                 ) {
  if (!(is.matrix(A))) stop("A must be a nonnegative square matrix")
  if (diff(dim(A))!=0) stop("A must be a nonnegative square matrix")
  if (any(A<0)) stop("A must be a nonnegative square matrix")
  if (alpha<0||1<alpha) stop("alpha must be in [0, 1]")
  n = nrow(A)
  if (any(1:n%notin%reduce(segments, base::union))) stop("segments do not cover 1:n")
  if (sum(sapply(segments, length))>n) stop("segments have overlap")
  one_segment = function(A, alpha, seg) {
    m = length(seg)
    Aexp = A[seg, -seg]
    Aimp = A[-seg, seg]
    Astar = A
    Astar[seg, -seg] = (alpha*sum(Aimp)/sum(Aexp)+(1-alpha))*Aexp
    Astar[-seg, seg] = (alpha+(1-alpha)*sum(Aexp)/sum(Aimp))*Aimp
    C = sum(Astar[,seg])/sum(Astar[seg, seg])
    Lambda = sapply(seg, \(i)(sum(Astar[i,])-C*sum(Astar[i, seg]))/m)%*%t(rep(1, m))
    list(seg = seg, Bhat_seg = C*Astar[seg, seg]+Lambda, lambda = Lambda[,1])
  }
  out_segments = lapply(segments, \(seg)one_segment(A, alpha, seg))
  Bhat = matrix(0, nrow=n, ncol=n)
  for (l in out_segments) { Bhat[l$seg, l$seg] = l$Bhat_seg }
  list(Bhat = Bhat, lambdas = lapply(out_segments, \(l)l$lambda))
}
