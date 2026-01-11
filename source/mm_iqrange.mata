*! version 1.1.2  Ben Jann  21dec2025
version 9.2
mata:

real matrix mm_iqrange(real matrix X, | real colvector w,
    transmorphic scalar method, real scalar fw, real scalar wd)
{
    real matrix q

    if (args()<2) w = 1
    if (args()<3) method = 2
    if (args()<4) fw = 0
    q = mm_quantile(X, w, (.25 \ .75), method, fw, wd)
    return(q[2,] - q[1,])
}

real scalar _mm_iqrange(real colvector X, | real colvector w,
    transmorphic scalar method, real scalar fw, real scalar wd)
{   // X assumed sorted and non-missing
    // w assumed non-missing and non-negative
    real matrix q

    if (args()<2) w = 1
    if (args()<3) method = 2
    if (args()<4) fw = 0
    q = _mm_quantile(X, w, (.25 \ .75), method, fw, wd)
    return(q[2] - q[1])
}

end
