*! version 1.0.0  20nov2026  Ben Jann
version 11
mata:

transmorphic matrix mm_rowdrop(transmorphic matrix X, real vector p)
{
    real scalar    l
    real colvector q
    
    l = length(p)
    if (!l) return(X) // keep all
    if (l==1) {; if (p>=.) return(J(0, cols(X), missingof(X))); } // drop all
    q    = J(rows(X), 1, 1)
    q[p] = J(l, 1, 0)
    if (q==0) return(J(0,1,.)) // avoid 0 x 0
    return(select(X, q))
}

transmorphic matrix mm_coldrop(transmorphic matrix X, real vector p)
{
    real scalar    l
    real rowvector q
    
    l = length(p)
    if (!l) return(X) // keep all
    if (l==1) {; if (p>=.) return(J(rows(X), 0, missingof(X))); } // drop all
    q    = J(1, cols(X), 1)
    q[p] = J(1, l, 0)
    if (q==0) return(J(1,0,.)) // avoid 0 x 0
    return(select(X, q))
}

real vector mm_compindex(real vector p, | real scalar n0)
{
    real scalar n, l
    real vector q
    
    if (n0<.) n = n0
    else {
        n = max(p)
        if (n>=.) {
            if (length(p)) _error(3301) // p contains missing
            else           n = 0        // p is void
        }
    }
    if (n<0) _error(3301)
    if ((l = cols(p))!=1) {
        q = J(1, n, 1)
        if (l) q[p] = J(1, l, 0)
        else if (n==0) return(q) // n = 0 and length(p) = 0
        return(select(1..n, q))
    }
    l = rows(p)
    q = J(n, 1, 1)
    if (l) {
        q[p] = J(l, 1, 0)
        if (q==0) return(J(0,1,.)) // avoid 0 x 0
    }
    else if (n==0) return(q) // n = 0 and length(p) = 0
    return(select(1::n, q))
}

end

