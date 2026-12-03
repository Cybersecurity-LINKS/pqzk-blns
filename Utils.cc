// Copyright 2025 Fondazione LINKS

// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at

//     http://www.apache.org/licenses/LICENSE-2.0

// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#include "Utils.h"


#ifdef ENABLE_FALCON
    //===============================================================
    // Function to convert a vector<int8_t> into an ZZX polynomial.
    // Convert each int8_t value into ZZ and set it as a coefficient.
    //===============================================================
    ZZX int8ArrayToZZX(const vector<int8_t>& vec)
    {
        ZZX poly;

        for (size_t i = 0; i < vec.size(); i++) 
        {
            SetCoeff(poly, i, ZZ(vec[i]));  // Set coefficient i to vec[i]
        }
        return poly;
    }

    //=================================================================================
    // Function to convert vector<uint16_t> into zz_pX over a finite field modulo q0.
    // Convert uint16_t values into zz_p elements and set them as coefficients.
    //=================================================================================
    zz_pX uint16ArrayToZZ_pX(const vector<uint16_t>& vec)
    {
        // NOTE: assuming that current modulus is q0
        zz_pX poly;

        for (size_t i = 0; i < vec.size(); i++) 
        {
            SetCoeff(poly, i, zz_p(vec[i]));  // Set coefficient i to vec[i] mod q0
        }

        return poly;
    }

    //=================================================================================
    // Function to convert vec_ZZ to vector<uint16_t>.
    //=================================================================================
    vector<uint16_t> vecZZtoUint16(const vec_ZZ& input)
    {
        unsigned int        val;
        vector<uint16_t>    output;    
        output.reserve(input.length());  // Reserve space for efficiency

        for (long i = 0; i < input.length(); i++)
        {
            val = conv<unsigned int>(input[i]);  // Convert ZZ to uint first
            //if (val < 0 || val > 65535) {  // Ensure it's within uint16_t range
            //    throw runtime_error("Value out of range for uint16_t.");
            //}

            // Extract lower 16 bits only, it doesn't use the 16 higher (2^17>>12289)
            output.push_back(static_cast<uint16_t>(val & 0xFFFF));

        }
        return output;
    }

    //=================================================================================
    // Function to convert ZZX to vector<uint8_t>.
    //=================================================================================
    vector<uint8_t> convertToUint8(const ZZX& poly)
    {
        ulong           coefficient;
        vector<uint8_t> poly_uint8;
        poly_uint8.resize(d0 + 1);
        
        for (long i = 0; i <= d0; i++)
        {
            coefficient = conv<long>(coeff(poly,i));  // Convert coefficient to long
            poly_uint8[i] = static_cast<uint8_t>(static_cast<uint8_t>(coefficient + 256) & 0xFF); // Ensure it's uint8_t
        }

        return poly_uint8;
    }

    //=================================================================================
    // Function to convert an int16_t array to a vec_ZZ.
    //=================================================================================
    vec_ZZ int16ToVecZZ(const int16_t* arr, size_t len)
    {
        vec_ZZ result;  // Create an empty vec_ZZ
        result.SetLength(len);  // Set the length to match the input array

        // Convert each element from int16_t to ZZ and store in vec_ZZ
        for (size_t i = 0; i < len; i++)
        {
            result[i] = conv<ZZ>(arr[i]);  // Convert int16_t to ZZ and store in the vec_ZZ
        }

        return result;
    }

#endif

//==============================================================================
// GenRandBytes - Generate n random bytes using the cryptographically strong 
//                pseudo-random number generator from NTL
//==============================================================================
void GenRandBytes(uint8_t *out, const long n)
{
    RandomStream& RS = GetCurrentRandomStream();
    RS.get(reinterpret_cast<unsigned char*>(out), n);

    // for(long i=0; i<n; i++)
    // {
    //     printf("%02x", out[i]);
    // }
    // printf("\n");

    // return out
}


//==============================================================================
// Phi - Function to define phi = X^d0 + 1
//==============================================================================
ZZX Phi()
{
    ZZX phi;

    phi.SetLength(d0+1);
    // phi[0]  = 1;
    SetCoeff(phi, 0, 1);
    // phi[d0] = 1;
    SetCoeff(phi, d0, 1);

    return phi;
}


//==============================================================================
// ModPhi(_hat)(_q) - Fast algorithms to compute p % phi (or  p % phi_hat), 
//                    without or with modulo q (or q_hat) on all coefficients
//==============================================================================
ZZX ModPhi(const ZZX& p)
{
    return (trunc(p, d0) - RightShift(p, d0));
}

zz_pX ModPhi_q(const zz_pX& p)
{
    return (trunc(p, d0) - RightShift(p, d0));
}

ZZX ModPhi_hat(const ZZX& p)
{
    return (trunc(p, d_hat) - RightShift(p, d_hat));
}

zz_pX ModPhi_hat_q(const zz_pX& p)
{
    return (trunc(p, d_hat) - RightShift(p, d_hat));
}

void ModPhi_hat_q_inplace(zz_pX& x)
{
    ulong j;
    const ulong len = x.rep.length();

    if (len <= d_hat)
    {
        x.normalize();
        return;
    }

    // Assumption: len <= 2*d_hat in the hot path.
    // Reduction modulo X^d_hat + 1:
    // x[j - d_hat] -= x[j] for j >= d_hat.
    for (j = d_hat; j < len; ++j)
    {
        x.rep[j - d_hat] -= x.rep[j];
    }

    x.rep.SetLength(d_hat);
    x.normalize();
}

void PowerOfTwo_ModPhi_hat(
    ZZX& out,
    const ZZX& base,
    long exponent)
{
    assert(exponent > 0);
    assert((exponent & (exponent - 1)) == 0);

    out = base;

    ZZX squared;

    while (exponent > 1)
    {
        sqr(squared, out);
        out = ModPhi_hat(squared);

        exponent >>= 1;
    }
}


//==============================================================================
// OGS_Ortho - Optimized Gram-Schmidt Orthogonalization function.
//             For an input matrix              B      ∈ Z^(2d×2d) 
//             it returns the matrix            Bt     ∈ R^(2d×2d)
//             and the vector of squared norms  Norms2 ∈ R^(2d)
//==============================================================================
// NOTE: optimized version with double instead of RR,
//       based on Chapter 4 in https://tprest.github.io/pdf/pub/thesis-thomas-prest.pdf
void OGS_Ortho(mat_D& Bt, vec_D& Norms2, const mat_L& B)
{
    long    i, k;  
    double  Ck, Dk, CDk;
    vec_D   v, v1;

    Bt.SetDims(2*d0, 2*d0);
    v.SetLength(2*d0);
    v1.SetLength(2*d0);
    Norms2.SetLength(2*d0);
    
    Bt[0] = conv<vec_D>(B[0]);
   
    for(i=0; i<d0-1; i++)
    {    
        v[i]    = Bt[0][i+1];
        v[i+d0] = Bt[0][i+1+d0];
    }

    v[d0-1]   = -Bt[0][0];
    v[2*d0-1] = -Bt[0][d0];

    v1 = v;

    Ck = InnerProdD(v1, Bt[0]);
    Dk = Norm2D(v1);
    Norms2[0] = Dk;

    for(k=1; k<d0; k++)
    {
        CDk = Ck/Dk;
        Bt[k][0]  = -Bt[k-1][d0-1]   + CDk*v[d0-1];
        Bt[k][d0] = -Bt[k-1][2*d0-1] + CDk*v[2*d0-1];
        
        for(i=1; i<d0; i++)
        {
            Bt[k][i]    = Bt[k-1][i-1]    - CDk*v[i-1];
            Bt[k][i+d0] = Bt[k-1][i+d0-1] - CDk*v[i+d0-1];
        }

        for(i=0; i<2*d0; i++)
        {
            v[i] -= CDk*Bt[k-1][i];
        }
        
        Dk = Dk - Ck*CDk;
        Ck = InnerProdD(v1, Bt[k]); 
        Norms2[k] = Dk;
    }

    for(i=0; i<d0; i++)
    {    
        Bt[d0][d0+i] =  Bt[d0-1][d0-1-i]*q0/Dk;
        Bt[d0][i]    = -Bt[d0-1][2*d0-1-i]*q0/Dk;
    }

    for(i=0; i<d0-1; i++)
    {
        v[i]    = Bt[d0][i+1];
        v[i+d0] = Bt[d0][i+1+d0];
    }

    v[d0-1]   = -Bt[d0][0];
    v[2*d0-1] = -Bt[d0][d0];
    
    v1 = v;
   
    Ck = InnerProdD(v1, Bt[d0]);
    Dk = Norm2D(Bt[d0]);
    Norms2[d0] = Dk;

    for(k=d0+1; k<2*d0; k++)
    {
        CDk = Ck/Dk;
        Bt[k][0]  = -Bt[k-1][d0-1]   + CDk*v[d0-1];
        Bt[k][d0] = -Bt[k-1][2*d0-1] + CDk*v[2*d0-1];
        
        for(i=1; i<d0; i++)
        {
            Bt[k][i]    = Bt[k-1][i-1]    - CDk*v[i-1];
            Bt[k][i+d0] = Bt[k-1][i+d0-1] - CDk*v[i+d0-1];
        }
        
        for(i=0; i<2*d0; i++)
        {
            v[i] -= CDk*Bt[k-1][i];
        }
        
        Dk = Dk - Ck*CDk;
        Ck = InnerProdD(v1, Bt[k]); 
        Norms2[k] = Dk;  
    }

    // return Bt ← (b˜_1, ..., b˜_n)
}


//==============================================================================
// rot(f) - Returns anticircular matrix associated to polynomial f and integer d
// 
// NOTE: A_N(f) matrix as in Definition 1, page 28 of [DLP], 
//       it corresponds to transpose(rot(f)) with respect to [BLNS]
//==============================================================================
void rot(mat_L& M, const ZZX& f)
{
    ulong   i, j, dfu;
    long    df;
    
    // M.SetDims(d0, d0);
    // NOTE: the size of the output matrix M must be (d0, d0)
    df = deg(f);
       
    if(df!=-1)
    {
        dfu = ((unsigned) df);

        if(dfu>=d0)
        {
            assert(dfu<d0);
        }
            
        for(i=0; i<d0; i++)
        {
            for(j=0; j<i; j++)     
            {
                // M[i][j] = -f[d0-i+j];
                M[i][j] = conv<long>( -coeff(f, d0-i+j) );            
            }
            for(j=i; j<d0; j++)    
            {
                // M[i][j] = f[j-i];
                M[i][j] = conv<long>( coeff(f, j-i) );
            }
        }  
    }

    // return M; 
}


//==============================================================================
// rot_T(f) - rot function for a polynomial f modulo q
// 
// NOTE: multiplication matrix rot(f) as in page 8 of [BLNS], 
//       it corresponds to the transpose of the A_N(f) matrix in [DLP]
//==============================================================================
void rot_T(mat_zz_p& M, const zz_pX& f)
{
    ulong   i, j, dfu;
    long    df;

    // M.SetDims(d0, d0);
    // NOTE: the size of the output matrix M must be (d0, d0)
    df = deg(f);

    if(df==-1)
    {
        M.kill();
        return;
    }
    
    dfu = ((unsigned) df);

    if(dfu>=d0)
    {
        assert(dfu<d0);
    }
        
    for(i=0; i<d0; i++)
    {
        for(j=0; j<=i; j++)     
        {
            // M[i][j] = f[i-j];
            M[i][j] = coeff(f, i-j);
        }
        for(j=i+1; j<d0; j++)    
        {
            // M[i][j] = -f[d0-j+i];
            M[i][j] = -coeff(f, d0-j+i);
        }
    }    

    // return M;
}


//==============================================================================
// rot_vect(v) - same as rot_T function, but suitable to a polynomial vector v
// 
// NOTE: it applies the transpose(v) operation by using rot_T() 
//==============================================================================
void rot_vect( mat_zz_p& R, const vec_zz_pX& v )
{
    ulong       i, j, k, r, len;
    mat_zz_p    M;
    
    len = v.length();
    M.SetDims(d0, d0);
    // R.SetDims(d0, len*d0);
    // NOTE: the size of the output matrix R must be at least (d0, len*d0)

    r = 0;

    for(i=0; i<len; i++)
    {
        rot_T( M, v[i] );

        for(j=0; j<d0; j++)
        {
            for(k=0; k<d0; k++)
            {
                R[k][r] = M[k][j];
                // NOTE: subsequent M = rot(v[i]) appended in R as a row (not column!) of matrixes
            }
            r++;
        }
    }

    // return R;
}


//==============================================================================
// CoeffsX(x) - For an input polynomial vector x ∈ R^l, 
//              it returns the coefficient vector of x, Coeffs(x) ∈ Z^(l*d)
//==============================================================================
void CoeffsX(vec_ZZ& coeffs_x, const vec_ZZX& x, const ulong& l)
{
    ulong i, j;
    
    // ulong ld = l * d0;
    // coeffs_x.SetLength(ld);
    // NOTE: the size of the output vector coeffs_x must be at least (l * d0)
   
    for(i=0; i<l; i++)
    {
        for(j=0; j<d0; j++)     
        {
            // coeffs_x[d0*i + j] = x[i][j];
            coeffs_x[d0*i + j] = coeff(x[i], j);
        }        
    }      

    // return coeffs_x;
}


//==============================================================================
// CoeffsInv(c) - For an input vector of coefficients c ∈ Z^(l*d),
//                it returns the polynomial vector x = Coeffs^{−1}(c) ∈ R^l_q
//==============================================================================
void CoeffsInv(vec_zz_pX& x, const vec_zz_p& c, const ulong& l)
{
    ulong   i, j;
    
    x.SetLength(l);
   
    for(i=0; i<l; i++)
    {
        x[i].SetLength(d0);

        for(j=0; j<d0; j++)     
        {
            // x[i][j] = c[d0*i + j];
            SetCoeff(x[i], j, c[d0*i + j]);
        }        
    }      

    // return x;
}


//==============================================================================
// CoeffsInvX(c) - For an input vector of coefficients c ∈ Z^(l*d),
//                 it returns the polynomial vector x = Coeffs^{−1}(c) ∈ R^l
//==============================================================================
void CoeffsInvX(vec_ZZX& x, const vec_ZZ& c, const ulong& l)
{
    ulong   i, j;
    
    x.SetLength(l);
   
    for(i=0; i<l; i++)
    {
        x[i].SetLength(d0);

        for(j=0; j<d0; j++)     
        {
            // x[i][j] = c[d0*i + j];
            SetCoeff( x[i], j, c[d0*i + j] );
        }        
    }      

    // return x;
}


//==============================================================================
// CoeffsHat(x) - For an input polynomial vector x ∈ R_hat^l_(q_hat), 
//                it returns the coefficient vector of x, Coeffs(x) ∈ Z^(l*d_hat)_(q_hat)
//==============================================================================
void CoeffsHat(vec_zz_p& coeffs_x, const vec_zz_pX& x, const ulong& l)
{
    ulong   i, j, ld;
    
    ld = l * d_hat;   
    coeffs_x.SetLength(ld);    
   
    for(i=0; i<l; i++)
    {
        for(j=0; j<d_hat; j++)     
        {
            // coeffs_x[d_hat*i + j] = x[i][j];
            coeffs_x[d_hat*i + j] = coeff(x[i], j);
        }        
    }      

    // return coeffs_x;
}


//==============================================================================
// CoeffsInvHat(c) - For an input vector of coefficients c ∈ Z^(l*d_hat)_(q_hat),
//                   it returns the polynomial vector x = Coeffs^{−1}(c) ∈ R_hat^l_(q_hat)
//==============================================================================
void CoeffsInvHat(vec_zz_pX& x, const vec_zz_p& c, const ulong& l)
{
    ulong   i, j;
    
    x.SetLength(l);
   
    for(i=0; i<l; i++)
    {
        x[i].SetLength(d_hat);

        for(j=0; j<d_hat; j++)     
        {
            // x[i][j] = c[d_hat*i + j];
            SetCoeff( x[i], j, c[d_hat*i + j] );
        }        
    }      

    // return x;
}


//==============================================================================
// sigma_map(M, d) - This is the sigma automorphism that maps X --> X^(d-1),
//                   for example sigma(2X^2 + 3X + 5) = -2X^{d-2} -3X^{d-1} + 5.   
//                   Note that the result is mod d and mod phi = (X^d + 1).
//                   It takes as input a polynomial vector and its degree.
//                   It outputs the result of the automorphism.
//==============================================================================
void sigma_map(vec_zz_pX& N, const vec_zz_pX& M, const ulong& d)
{    
    ulong i, j, len;
  
    len = M.length();  
    N.SetLength(len);

    for(i=0; i<len; i++)
    {       
        N[i].SetLength(d);

        // N[i][0] = M[i][0];
        SetCoeff( N[i], 0, coeff(M[i], 0) );

        for(j=1; j<d; j++) // NOTE: j starts from 1 (not 0)
        {            
            // N[i][d - j] = -M[i][j];
            SetCoeff( N[i], (d - j), -coeff(M[i], j) );
        }        
    }

    // return N;
}

void sigma_map_opt(vec_zz_pX& N, const vec_zz_pX& M, const ulong& d)
{    
    ulong i, j, len;
  
    len = M.length();  
    N.SetLength(len);

    for(i=0; i<len; i++)
    {       
        N[i].SetLength(d);

        N[i][0] = M[i][0];

        for(j=1; j<d; j++) // NOTE: j starts from 1 (not 0)
        {            
            N[i][d - j] = -M[i][j];
        }        
    }

    // return N;
}

void sigma_map_opt_no_alloc(vec_zz_pX& N, const vec_zz_pX& M, const ulong& d)
{    
    ulong i, j, len;
  
    len = M.length();  

    for(i=0; i<len; i++)
    {
        N[i][0] = M[i][0];

        for(j=1; j<d; j++) // NOTE: j starts from 1 (not 0)
        {            
            N[i][d - j] = -M[i][j];
        }        
    }

    // return N;
}

void sigma_poly(zz_pX& N, const zz_pX& M, const ulong& d)
{    
    ulong j;

    N.SetLength(d);

    N[0] = M[0];

    for(j=1; j<d; j++) // NOTE: j starts from 1 (not 0)
    {            
        N[d - j] = -M[j];
    }   

    N.normalize();    
    // return N;
}

void sigma_poly_no_alloc(zz_pX& N, const zz_pX& M, const ulong& d)
{    
    ulong j;

    N[0] = M[0];

    for(j=1; j<d; j++) // NOTE: j starts from 1 (not 0)
    {            
        N[d - j] = -M[j];
    }   

    N.normalize();    
    // return N;
}


//==============================================================================
// sigma_vec_from_coeffs - Reads coeffs as m polynomials of d coefficients each
//                         (as Coeffs^-1) and adds g·σ of each of them to F:
//                         F[k] += g·σ( Σ_t coeffs[k·d + t]·X^t ),   k ∈ [m]
//
//      No polynomial products: one scalar multiplication per coefficient.
//
// Inputs:
// - coeffs:    coefficient vector, coeffs ∈ Z^(m*d)_(q_hat)
// - g:         scalar weight
// - m:         number of polynomials in coeffs and F
// - d:         number of coefficients per polynomial
//
// Output:
// - F:         F ∈ R^^(m)_(q_hat), each F[k] must already have d coefficients (rep length d)
//==============================================================================
void sigma_vec_from_coeffs(vec_zz_pX& F, const vec_zz_p& coeffs, const zz_p& g, const ulong m, const ulong d)
{
    for(ulong k=0; k<m; k++)
    {
        zz_p*       rep = F[k].rep.elts();
        const zz_p* src = coeffs.elts() + k*d;

        rep[0] += g * src[0];

        for(ulong t=1; t<d; t++)
        {
            rep[d - t] -= g * src[t];
        }
    }
}


//==============================================================================
// sigma_poly_from_coeffs - Returns σ of the polynomial whose d coefficients are
//                          coeffs[off], ..., coeffs[off + d - 1]:
//
//                          out = σ( Σ_t coeffs[off + t]·X^t ) = coeffs[off] - Σ_{t>=1} coeffs[off + t]·X^(d-t)
//
// Inputs:
// - coeffs:    coefficient vector
// - off:       index of the first coefficient
// - d:         number of coefficients of the polynomial
//
// Output:
// - out:       polynomial in R^_(q_hat) (overwritten)
//==============================================================================
void sigma_poly_from_coeffs(zz_pX& out, const vec_zz_p& coeffs, const ulong off, const ulong d)
{
    out.rep.SetLength(d);
    out.rep[0] = coeffs[off];

    for(ulong t=1; t<d; t++)
    {
        out.rep[d - t] = -coeffs[off + t];
    }

    out.normalize();
}

//=====================================================================================
// poly_mult  -  scalar product between two vectors of polynomials of length d0.
//=====================================================================================
zz_pX  poly_mult(const vec_zz_pX& f, const vec_zz_pX& g)
{
    long    i, len;
    zz_pX   h;
    
    len = f.length();

    if (len != g.length())
    {
        cout << "ERROR! Two input vectors must have the same dimensions" << endl;
        assert(len == g.length());
    }

    h.SetLength(d0);

    for(i=0; i<len; i++)
    {
        h +=  f[i] * g[i];
    }

    return ModPhi_q(h);  
    
}


//=====================================================================================
// poly_mult_hat  -  scalar product between two vectors of polynomials of length d_hat.
//=====================================================================================
zz_pX  poly_mult_hat(const vec_zz_pX& f, const vec_zz_pX& g)
{
    long    i, len;
    zz_pX   h;
    
    len = f.length();

    if (len != g.length())
    {
        cout << "ERROR! Two input vectors must have the same dimensions" << endl;
        assert(len == g.length());
    }

    h.SetLength(d_hat);

    for(i=0; i<len; i++)
    {
        h +=  f[i] * g[i];
    }
    
    return ModPhi_hat_q(h);   
}


void poly_mult_hat_opt_to(zz_pX& out,
                          const vec_zz_pX& f,
                          const vec_zz_pX& g,
                          zz_pX& scratch)
{
    assert(&out != &scratch);
    const long len = f.length();

    assert(len == g.length());
    assert(len > 0);

    mul(out, f[0], g[0]);

    for (long i = 1; i < len; i++)
    {
        mul(scratch, f[i], g[i]);
        add(out, out, scratch);
    }

    ModPhi_hat_q_inplace(out);
}

void add_negacyclic_shift(
    zz_pX& out,
    const zz_pX& a,
    const uint8_t shift,
    const bool plus,
    const long d)
{
    assert(d > 0 && d <= 128);
    assert(static_cast<long>(shift) < d);

    const long length = a.rep.length();

    if (length == 0)
        return;

    assert(length <= d);
    assert(out.rep.length() == d);

    const zz_p* source = a.rep.elts();
    zz_p* destination = out.rep.elts();

    const long shift_long = static_cast<long>(shift);

    // Coefficients that do not wrap.
    const long split = std::min(length, d - shift_long);

    if (plus)
    {
        for (long t = 0; t < split; ++t)
        {
            destination[t + shift_long] += source[t];
        }

        for (long t = split; t < length; ++t)
        {
            destination[t + shift_long - d] -= source[t];
        }
    }
    else
    {
        for (long t = 0; t < split; ++t)
        {
            destination[t + shift_long] -= source[t];
        }

        for (long t = split; t < length; ++t)
        {
            destination[t + shift_long - d] += source[t];
        }
    }
}

void clear_poly_fixed_length(
    zz_pX& polynomial,
    const long d
)
{
    polynomial.rep.SetLength(d);

    for (long j = 0; j < d; ++j)
    {
        clear(polynomial.rep[j]);
    }
}


//==============================================================================
// beta_shift_polys - Collapse the d-1 bimodal sign constraints into two polynomials.
//
// The constraints beta_3[k] = 0 (k = 1, ..., d-1) are combined with weights delta[k-1]
// through the linear forms L_k(z) = 1/2 * ( X^(-k) * z + X^k * sigma(z) ).
// Since the ring is commutative:
//
//   sum_k delta[k-1] * L_k(z) = 1/2 * ( z * P_neg + sigma(z) * P_pos ),
//
//   P_neg = sum_{k=1}^{d-1} delta[k-1] * X^(-k),
//   P_pos = sum_{k=1}^{d-1} delta[k-1] * X^k        (mod X^d + 1).
//
// P_neg and P_pos depend only on (mu, gamma), so they are built once per proof
// (only shifts and additions), and each evaluation of the sum costs 2 products
// instead of d-1.
//
// Input:
// - delta:   d-1 polynomials (delta[k-1] is the weight of constraint k), reduced mod X^d + 1
// - d:       ring degree (d_hat)
//
// Output:
// - P_neg, P_pos: polynomials reduced mod X^d + 1
//==============================================================================
void beta_shift_polys(zz_pX& P_neg, zz_pX& P_pos, const vec_zz_pX& delta, const long d)
{
    assert(delta.length() == d - 1);

    clear_poly_fixed_length(P_neg, d);
    clear_poly_fixed_length(P_pos, d);

    for (long k = 1; k < d; ++k)
    {
        // X^(-k) * delta = -X^(d-k) * delta   (negacyclic ring)
        add_negacyclic_shift(P_neg, delta[k - 1], static_cast<uint8_t>(d - k), false, d);

        // X^k * delta
        add_negacyclic_shift(P_pos, delta[k - 1], static_cast<uint8_t>(k), true, d);
    }

    P_neg.normalize();
    P_pos.normalize();
}


//==============================================================================
// beta_linear_forms_sum - out = 1/2 * ( b * P_neg + sigma_b * P_pos )  mod (X^d_hat + 1, q)
//
// Evaluates sum_k delta[k-1] * L_k(b) with P_neg, P_pos from beta_shift_polys().
//
// Input:
// - b, sigma_b:    polynomial and its automorphism sigma(b)
// - P_neg, P_pos:  output of beta_shift_polys()
// - inverse_two:   1/2 mod q
// - scratch:       temporary polynomial (must be different from out)
//==============================================================================
void beta_linear_forms_sum(zz_pX& out, const zz_pX& b, const zz_pX& sigma_b, const zz_pX& P_neg, const zz_pX& P_pos, const zz_p& inverse_two, zz_pX& scratch)
{
    assert(&out != &scratch);

    mul(out, b, P_neg);
    mul(scratch, sigma_b, P_pos);
    add(out, out, scratch);
    mul(out, out, inverse_two);

    ModPhi_hat_q_inplace(out);
}

static inline void add_mul_ternary_block(
    zz_pX& out,
    const zz_pX& polynomial,
    const TernaryCoeffStructure& ternary,
    const long block,
    const long d)
{
    assert(d > 0 && d <= 128);
    assert(block >= 0);
    assert(
        static_cast<size_t>(block + 1) <
        ternary.offsets.size()
    );

    const size_t begin =
        static_cast<size_t>(ternary.offsets[block]);

    const size_t end =
        static_cast<size_t>(ternary.offsets[block + 1]);

    assert(begin <= end);
    assert(end <= ternary.entries.size());

    const uint8_t* entries = ternary.entries.data();

    for (size_t entry = begin; entry < end; ++entry)
    {
        const uint8_t encoded = entries[entry];

        add_negacyclic_shift(
            out,
            polynomial,
            ternary_entry_pos(encoded),
            ternary_entry_is_plus(encoded),
            d
        );
    }
}

void ternary_poly_inner_product_to(
    zz_pX& out,
    const vec_zz_pX& f,
    const TernaryCoeffStructure& s_raw,
    const long d)
{
    assert(d > 0 && d <= 128);
    assert(
        s_raw.offsets.size() ==
        static_cast<size_t>(f.length() + 1)
    );

    out.SetLength(d);
    clear(out.rep);

    const long len = f.length();

    for (long k = 0; k < len; ++k)
    {
        add_mul_ternary_block(
            out,
            f[k],
            s_raw,
            k,
            d
        );
    }

    out.normalize();
}

void ternary_poly_mul_to(
    zz_pX& out,
    const zz_pX& polynomial,
    const TernaryCoeffStructure& ternary_vector,
    const long block,
    const long d)
{
    assert(d > 0 && d <= 128);
    assert(block >= 0);
    assert(
        static_cast<size_t>(block + 1) <
        ternary_vector.offsets.size()
    );

    out.SetLength(d);
    clear(out.rep);

    const size_t begin =
        static_cast<size_t>(ternary_vector.offsets[block]);

    const size_t end =
        static_cast<size_t>(ternary_vector.offsets[block + 1]);

    assert(begin <= end);
    assert(end <= ternary_vector.entries.size());

    const uint8_t* entries = ternary_vector.entries.data();

    for (size_t entry = begin; entry < end; ++entry)
    {
        const uint8_t encoded = entries[entry];

        add_negacyclic_shift(
            out,
            polynomial,
            ternary_entry_pos(encoded),
            ternary_entry_is_plus(encoded),
            d
        );
    }

    out.normalize();
}

//=====================================================================================
// Compute_f -  Compute the function f(x) associated with the ISIS_f problem
//                    f(x) := Coeffs^(−1)(B_f · enc(x)) ∈ R^n_q   
//              where B_f ∈ Z^(nd×t)_q  is a randomly chosen matrix.
//=====================================================================================
zz_pX   Compute_f(const mat_zz_p& B_f, const ZZ& x)
{    
    const ulong n = 1;    
    // NOTE: assuming  n = 1, thus B_f ∈ Z^(d×t)_q  and  f(x) ∈ R_q 

    ulong       i;    
    vec_zz_p    enc_x;
    vec_zz_pX   vec_f;
    zz_pX       f_x;
    
    // Compute enc(x) ∈ {0, 1}^t, the binary decomposition of (x−1)   
    enc_x.SetLength(t0);

    for(i=0; i<t0; i++)
    {
        enc_x[i] = bit(x-1, i);
    }

    // Compute f(x) := Coeffs^(−1)(B_f · enc(x)) 
    CoeffsInv(vec_f, B_f*enc_x, n);

    f_x = vec_f[0];

    return f_x;
}


//==============================================================================
// Norm2 - Compute the squared norm of a vector v of integers, without modulo.
//==============================================================================
ZZ  Norm2(const vec_ZZ& v)
{
    long    i;
    ZZ      norm2;

    norm2 = 0;

    for(i=0; i<(v.length()); i++)
    {
        // norm2 = norm2 + v[i]*v[i];
        norm2 += sqr( v[i] );
    }   

    return norm2;
}


//==============================================================================
// Norm2m - Compute the squared norm of a vector v of integers with modulo q.
//==============================================================================
ZZ  Norm2m(const vec_zz_p& v, const long& q)
{
    long    i;
    ZZ      norm2, thresh, v_i;

    thresh = q/2; 
    // NOTE: thresh = floor(q/2);

    norm2 = 0;

    for(i=0; i<(v.length()); i++)
    {
        v_i = conv<ZZ>( v[i] );

        if (v_i > thresh)
        {
            v_i -= q;
        }
        
        // norm2 = norm2 + v[i]*v[i];
        norm2 += sqr( v_i );
    }   

    return norm2;
}


//==============================================================================
// Norm2X - Compute the squared norm of a vector v of polynomials with d coefficients.
//==============================================================================
ZZ  Norm2X(const vec_ZZX& v, const long& d)
{
    long    i, j;
    ZZ      norm2;

    norm2 = 0;

    for(i=0; i<(v.length()); i++)
    {
        for(j=0; j<d; j++)
        { 
            // norm2 = norm2 + v[i][j] * v[i][j];
            norm2 += sqr( coeff(v[i], j) );
        }
    }  

    return norm2;
}


//==============================================================================
// Norm2Xm - Compute the squared norm of a vector v of polynomials 
//           with d coefficients with modulo q.
//==============================================================================
ZZ  Norm2Xm(const vec_zz_pX& v, const long& d, const long& q)
{
    long    i, j;
    ZZ      norm2, thresh, v_ij;

    thresh = q/2; 
    // NOTE: thresh = floor(q/2);

    norm2 = 0;

    for(i=0; i<(v.length()); i++)
    {
        for(j=0; j<d; j++)
        { 
            v_ij = conv<ZZ>( coeff(v[i], j) );

            if (v_ij > thresh)
            {
                v_ij -= q;
            }
            
            // norm2 = norm2 + v[i][j] * v[i][j];
            norm2 += sqr( v_ij );
        }
    }  

    return norm2;
}


//=================================================================================
// Norm2D - Compute the squared norm of a vector v of doubles.
//=================================================================================
double  Norm2D(const vec_D& v)
{
    long    i;
    double  norm2;

    norm2 = 0;

    for(i=0; i<(v.length()); i++)
    {
        norm2 += v[i] * v[i];
    }   

    return norm2;
}


//=================================================================================
// InnerProdD - Compute the inner product of two vectors a & b of doubles.
//=================================================================================
double  InnerProdD(const vec_D& a, const vec_D& b)
{
    long    i, len;
    double      prod;

    len = a.length();
    assert(len == b.length());

    prod = 0;
    
    for(i=0; i<len; i++)
    {
        prod += a[i] * b[i];
    }   

    return prod;
}


//=================================================================================
// Compute_idx_hid - Compute the vector with indexes of undisclosed attributes, 
//                   given the indexes of disclosed attributes (idx_pub) 
//                   and the total number of attributes (l0).
//=================================================================================
vec_UL Compute_idx_hid(const vec_UL &idx_pub)
{
    ulong   i;
    long    j, k;
    vec_UL  idx_hid;

    const long R = idx_pub.length();  // Number of attribute indexes that are disclosed (revealed)
    const long U = l0 - R;                // Number of attribute indexes that are undisclosed (hidden)
    
    if (U < 0)
    {
        cout << "ERROR! Invalid indexes of disclosed attributes: " << idx_pub << endl;
        assert(U >= 0);
    }
    
    for(j=0; j<R; j++)
    {
        if ((idx_pub[j] < 0 ) || (idx_pub[j] > (l0 - 1)))
        {
            cout << "ERROR! Invalid index of disclosed attributes: " << idx_pub[j] << endl;
            assert((idx_pub[j] >= 0 ) && (idx_pub[j] < l0));
        }
    }

    j = 0;
    k = 0;

    // Compute the vector of undisclosed indexes
    idx_hid.SetLength(U);

    for(i=0; i<l0; i++)
    {
        if ((R > 0) && (j < R) && (i == idx_pub[j]))
        {
            j++;
        }
        else
        {
            idx_hid[k] = i;
            k++;
        }
    }

    return idx_hid;
}


//=================================================================================
// Get_timestamp - Return the timestamp for the current date/time.
//=================================================================================
string Get_timestamp(const bool print_timestamp)
{
    char    timestamp[50];
    time_t  ts = time(NULL);
    struct  tm datetime = *localtime(&ts);

    strftime(timestamp, 50, "%e-%B-%Y-%H:%M", &datetime);

    if (print_timestamp)
    {
        cout << "  Timestamp: " << timestamp << endl;
    }

    return string(timestamp);
}


#ifdef  USE_REVOCATION

    //=================================================================================
    // Wait_till_next_min - If necessary, WAIT until the next integer minute.
    //=================================================================================
    void Wait_till_next_min(const bool print_timestamp, const int min_interval)
    {
        char    sec[3];
        int     interval;
        time_t  ts = time(NULL);
        struct  tm datetime = *localtime(&ts);
        
        if (print_timestamp)
        {
            Get_timestamp(print_timestamp);
        }
        
        // Compute the remaining interval in seconds until the next integer minute
        strftime(sec, 3, "%S", &datetime);
        interval = 60 - conv<int>(sec);

        // If necessary, WAIT until the next integer minute
        if (interval < min_interval)
        {
            cout << "  Wait until next minute. Sleep for " << interval << " s..." << endl;
            sleep(interval);

            ts = time(NULL);
            datetime = *localtime(&ts);
        }

        if (print_timestamp)
        {
            Get_timestamp(print_timestamp);
        }
    }

#endif