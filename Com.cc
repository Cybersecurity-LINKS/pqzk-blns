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

#include "Com.h"


//==============================================================================
// Proof encoding helpers (shared by Prove_Com and Verify_Com)
//
// Proof layout (bit-packed, see pack_* functions in serialize.cc):
//   valid | t_A | t_y | z_3 | t_g | h | t | f0 | c | z_1 | z_2
//
// - t_A, t_y, t_g, h, t, f0: uniform mod q1_hat, nbits = ceil(log2(q1_hat-1)) bits each
// - z_1, z_2, z_3: centered, fixed width derived from the verifier norm bounds
// - c: the challenge is sent instead of w (as in Dilithium / LNP22);
//      the verifier recomputes w = A_1*z_1 + A_2*z_2 - c*t_A and checks c against the hash
//==============================================================================

// Squared L2 bounds checked by the verifier (step 20.1) and bit widths of the
// centered encodings of z_1, z_2, z_3.
// Since |z_i[j]| <= ||z_i||_2 <= floor(sqrt(B2_i)) < 2^(nbits_zi - 1),
// every z_i accepted by the verifier fits in nbits_zi bits (two's complement).
typedef struct
{
    ZZ      B2_1, B2_2, B2_3;
    int     nbits_z1, nbits_z2, nbits_z3;
} COM_Z_BOUNDS_t;

static void Com_z_bounds(COM_Z_BOUNDS_t& zb, const ZZ& B_goth2, const ulong m1, const ulong m2)
{
    // s1_goth = alpha_1*nu0*B_goth
    // s2_goth = alpha_2*nu0*sqrt(m2*d_hat)
    // s3_goth = alpha_3*w_max(lambda0)*B_goth
    // NOTE: all values are squared, to avoid sqrt and floating points
    const ZZ  s1_goth2  = sqr(ZZ(alpha_1)  * ZZ(nu0))   * B_goth2;
    const ZZ  s2_goth2  = sqr(ZZ(alpha_2)  * ZZ(nu0))   * ( m2 * ZZ(d_hat) );
    const ZZ  s3_goth2  = sqr(ZZ(alpha_3)) * ZZ(w_max2) * B_goth2;

    zb.B2_1 = s1_goth2 * ( 2*m1*ZZ(d_hat) );
    zb.B2_2 = s2_goth2 * ( 2*m2*ZZ(d_hat) );
    zb.B2_3 = RoundToZZ( sqr(RR(1.7)) * conv<RR>(s3_goth2) * RR(256) );
    // NOTE:  B2_3 is a floating point (due to 1.7 factor), rounded to nearest integer

    zb.nbits_z1 = NumBits(SqrRoot(zb.B2_1)) + 1;
    zb.nbits_z2 = NumBits(SqrRoot(zb.B2_2)) + 1;
    zb.nbits_z3 = NumBits(SqrRoot(zb.B2_3)) + 1;
}

long  idx_Com; // Global variable, for benchmarking purposes


//==============================================================================
// Preprocessing_Com -  Preprocessing function (PreprocessingProve^HCom_Com). 
//                      It takes as input (s0, B_goth) with B_goth ≥ ||s||. 
//                      It returns s such that B_goth = ||s||.
// 
// Inputs:
// - s0:            vector s0 ∈ Z^(|idx_hid|·h + ℓr·d)
// - B_goth2:       bound  B_goth^2 ∈ Z≥0 (it is a scalar)
// - num_idx_hid:   number of undisclosed attributes (hidden)
//
// Output:
// - s:             vector s  ∈ Z^(|idx_hid|·h + ℓr·d + d_hat)_(q_hat)
//==============================================================================
// NOTE: zero padding of P, s already done in H_VerCred1
void  Preprocessing_Com(vec_zz_p& s, const vec_ZZ& s0, const ZZ& B_goth2, const long &num_idx_hid)
{
    // NOTE: assuming that current modulus is q1_hat (not q0)
    long    i;//j;
    ZZ      diff; //a1, a2, a3, a4;
    vec_ZZ  a;
    
    const long  idxhlrd = (num_idx_hid * h0) + (lr0 * d0); //|idx_hid|·h + ℓr·d
    
    // diff = B_goth^2 − ||s||^2
    diff = (B_goth2 - Norm2(s0));
    
    if (diff < 0)
    {
        cout << "ERROR! (B_goth^2 - ||s||^2) must be positive: " << diff << endl;
        throw std::runtime_error("(B_goth^2 - ||s||^2) must be non-negative");
    }
    else if (diff == 0)
    {
        cout << "WARNING! (B_goth^2 - ||s||^2) == 0 " << endl;
    }

    // diff = diff % q1_hat;
    // NOTE: diff mod q1_hat, to speed up sum_of_four_squares


    // 1. (a1, a2, a3, a4) ← SumOfFourSquares(B_goth^2 − ||s||^2),   (a1, a2, a3, a4) ∈ Z^4
    // sum_of_four_squares(a1, a2, a3, a4, diff);
    // NOTE: sum_of_four_squares (too slow) replaced with fast_sum_of_squares
    fast_sum_of_squares(a, diff);

    // 2. a ← (a1, a2, a3, a4, 0, ... , 0),  a ∈ Z^(d_hat)
    // NOTE: add d_hat − 4 zeros

    // 3. s ← (s0, a),   s ∈ Z^(|idx_hid|·h + ℓr·d + d_hat)_(q_hat)
    s = conv<vec_zz_p>(s0);
    
    for(i=0; i<a.length(); i++)
    {
        s[idxhlrd+i] = conv<zz_p>(a[i]);
    }

    // 4. P ← [P0,  0_(d × d_hat)],   P ∈ Z^[d x (|idx_hid|·h + ℓr·d + d_hat]_(q_hat)
    
    // 5. return (P, s)
}


//==============================================================================
// Prove_Com   -    Computes the Commitment (Prove^HCom_Com). 
//                  This function takes as input crs, (P, u, B_goth), and w.
//                  If all the checks pass, it returns the proof π.
// 
// Inputs:
// - seed_crs:      initial public seed for crs structure
// - crs:           structure crs_Com, generated by Hcrs from seed_crs
// - seed_ipk:      public seed for completing Issuer Public Key
// - (P,u,B_goth2): this triplet corresponds to x, with:
//                  P ∈ Z^[d x (m1*d_hat)]_(q_hat)
//                  u ∈ Z^(d)_(q_hat)
//                  B_goth^2 ∈ Z≥0 (it is a scalar)
// - w0:            it contains the vector s0 ∈ Z^(m1*d_hat)
//                  NOTE: (|idx_hid|*h + l_r*d + d_hat) == (m1 * d_hat)
// - idx_hid:       indexes of undisclosed attributes (hidden)
//  
// Output:
// - Pi_ptr:        pointer to proof (π) data
//==============================================================================
void Prove_Com(uint8_t** Pi_ptr, const uint8_t* seed_crs, const CRS_t& crs, const uint8_t* seed_ipk, const mat_zz_p& P, const vec_zz_p& u0, const ZZ& B_goth2, const vec_ZZ& w0, const vec_UL &idx_hid)
{
    // NOTE: assuming that current modulus is q1_hat (not q0)

    ulong               i, j, k, idx;
    long                rst, b1, b2, b3;
    Mat<zz_pX>          B, D2_2_1;
    vec_zz_pX           u, g;
    vec_zz_pX           h_part1, h_part2;
    vec_zz_pX           r_j, p_j, mu, tmp_vec, y;
    vec_zz_pX           d_1, acc_vec, sigma_s_1, D2_y, sigma_y_1;
    vec_zz_pX           s_1, s_2, y_1, y_2, y_3;
    vec_zz_pX           c_s1, c_s2;
    zz_pX               c, h_part3, acc, sum, f1;
    RR                  alpha_i;
    Mat<zz_pX>          e_, e_prime;
    Mat<zz_pX>          sigma_r_, sigma_p_, sigma_e_, sigma_e_prime_;
    mat_zz_p            R_goth, gamma;
    vec_zz_p            s, e_tmp, coeffs_R_goth_mult_s1, coeffs_y3;
    HASH_STATE_t       *state0, *state;
    size_t              len_idx_hid, len_u0, len_B_goth2, max_len;
    size_t              len_t_A, len_t_y, len_t_g, len_w, len_z_3, len_h;
    size_t              len_t, len_f0, len_z_1, len_z_2, len_valid, len_Pi, len_c;
    uint8_t            *buffer, *Pi_bytes0, *Pi_bytes;
    vector<size_t>      lengths;
    PROOF_C_t           Pi;


    // Initialise constants
    const ulong         num_idx_hid = idx_hid.length(); // number of undisclosed attributes (hidden)
    const ulong         n           = n_Com;
    const ulong         m1          = ((num_idx_hid*h0 + lr0*d0 + d_hat)/d_hat);    // m_1 for Π^Com_NIZK
    const ulong         m2          = m2_Com;                                       // m_2 for Π^Com_NIZK
    const ulong         d_d_hat     = (d0/d_hat);
    const ulong         n256        = (256/d_hat);
    const ulong         m1_n256_tau = 2*m1 + 2*(n256 + tau_Com);
    #ifdef VERBOSE
    const int           nbits0      = ceil(log2(conv<double>(q0-1)));
    #endif
    const int           nbits       = ceil(log2(conv<double>(q1_hat-1)));

    // Initialise the "goth" constants
    const RR  B_goth = sqrt(conv<RR>(B_goth2));
    // s1_goth = alpha_1*nu0*B_goth
    // s2_goth = alpha_2*nu0*sqrt(m2*d_hat)
    // s3_goth = alpha_3*w_max(lambda0)*B_goth    
    const RR  s1_goth = RR(alpha_1 * nu0) * B_goth;
    const RR  s2_goth = RR(alpha_2 * nu0) * sqrt( RR(m2*d_hat) );
    const RR  s3_goth = RR(alpha_3 * w_max) * B_goth;
    const double s1_goth_d = conv<double>(s1_goth);
    const double s2_goth_d = conv<double>(s2_goth);
    const double s3_goth_d = conv<double>(s3_goth);
    
    // M1 := exp(sqrt(2(λ+1)/log e) * 1/α_1 + 1/2α_1^2
    // M2 := exp(sqrt(2(λ+1)/log e) * 1/α_2 + 1/2α_2^2
    // M3 := exp(sqrt(2(λ+1)/log e) * 1/α_3 + 1/2α_3^2    
    alpha_i = RR(alpha_1);
    const RR  M_1 = exp( sqrt( RR(2*(lambda0 + 1)) / log2e_Const ) * 1/alpha_i + 1/(2*sqr(alpha_i)));
    alpha_i = RR(alpha_2);
    const RR  M_2 = exp( sqrt( RR(2*(lambda0 + 1)) / log2e_Const ) * 1/alpha_i + 1/(2*sqr(alpha_i)));
    alpha_i = RR(alpha_3);
    const RR  M_3 = exp( sqrt( RR(2*(lambda0 + 1)) / log2e_Const ) * 1/alpha_i + 1/(2*sqr(alpha_i)));


    // 1. Retrieve from crs_Com
    // A_1     = crs[0];    // ∈ (R^_q^)^(n x m1)
    // A_2     = crs[1];    // ∈ (R^_q^)^(n x m2)
    // B_y     = crs[2];    // ∈ (R^_q^)^(256/d^ x m2)
    // B_g     = crs[3];    // ∈ (R^_q^)^(tau_Com x m2)
    // b       = crs[4][0]; // ∈ (R^_q^)^(m2)         NOTE: b in crs is a (1 x m_2) matrix

    // 2. (P, u, B_goth) ← x
    // NOTE: directly provided as inputs

    // 3. s ← w
    // s0 = w0;    
    
    // 4. (P, s) ← PreprocessingProve^HCom_Com (P, s, B_goth)
    // P ∈ Z^[d x (|idx_hid|·h + ℓr·d + d_hat]_(q_hat)
    // s ∈ Z^(|idx_hid|·h + ℓr·d + d_hat)_(q_hat)
    Preprocessing_Com(s, w0, B_goth2, num_idx_hid);

    // 5. Initialize rst ∈ Z, scalar
    rst     = 0;

    // 6. Initialize idx ∈ N, scalar
    idx     = 0;

    // 7.1 Convert vector s into polynomial vector s_1 ∈ R^^(m1)_(q_hat)
    CoeffsInvHat(s_1, s, m1);

    // 7.2 Convert vector u0 into polynomial vector u ∈ R^^(d/d_hat)_(q_hat)
    CoeffsInvHat(u, u0, d_d_hat);


    // Initialize the custom Hash function
    // NOTE: using seed_crs, seed_ipk, idx_hid, instead of crs, P to speedup Hash_Init        
    // len_seed  = SEED_LEN;                                        // uint8*    - 32 bytes
    len_idx_hid  = calc_ser_size_vec_UL(num_idx_hid);               // uint8*    - |idx_hid| bytes
    len_u0       = calc_ser_size_vec_zz_p_minbyte(d0, nbits);       // vec_zz_p
    len_B_goth2  = calc_ser_size_ZZ();                              // ZZ (long) - 8 bytes
    // cout << "  Size Hash_Init: " << (SEED_LEN + SEED_LEN + len_idx_hid + len_u0 + len_B_goth2) << " Bytes" << endl; 

    lengths = {len_idx_hid, len_u0, len_B_goth2};
    max_len = *max_element(begin(lengths), end(lengths)); 
    buffer = new uint8_t[max_len]; 

    state0 = Hash_Init(seed_crs, SEED_LEN);
    Hash_Update(state0, seed_ipk, SEED_LEN);
    serialize_vec_UL(buffer, len_idx_hid, num_idx_hid, idx_hid);
    Hash_Update(state0, buffer, len_idx_hid);
    serialize_minbyte_vec_zz_p(buffer, len_u0, d0, nbits, u0);
    Hash_Update(state0, buffer, len_u0);
    serialize_ZZ(buffer, len_B_goth2, B_goth2);
    Hash_Update(state0, buffer, len_B_goth2);
         
    delete[] buffer;

    // Norm bounds of the verifier and bit widths of z_1, z_2, z_3
    COM_Z_BOUNDS_t zb;
    Com_z_bounds(zb, B_goth2, m1, m2);

    // Compute the number of bytes for each component of the proof Pi (bit-packed)
    len_valid = 1;                                                  // uint8     - 1 byte
    len_t_A = calc_ser_size_packed(n * d_hat, nbits);               // vec_zz_pX
    len_t_y = calc_ser_size_packed(n256 * d_hat, nbits);            // vec_zz_pX
    len_t_g = calc_ser_size_packed(tau_Com * d_hat, nbits);         // vec_zz_pX
    len_w   = calc_ser_size_packed(n * d_hat, nbits);               // vec_zz_pX, hashed but NOT sent
    len_z_3 = calc_ser_size_packed(256, zb.nbits_z3);               // vec_zz_p,  centered
    len_h   = calc_ser_size_packed(tau_Com * d_hat, nbits);         // vec_zz_pX
    len_t   = calc_ser_size_packed(d_hat, nbits);                   // zz_pX
    len_f0  = calc_ser_size_packed(d_hat, nbits);                   // zz_pX
    len_c   = calc_ser_size_challenge();                            // challenge c, sent instead of w
    len_z_1 = calc_ser_size_packed(m1 * d_hat, zb.nbits_z1);        // vec_zz_pX, centered
    len_z_2 = calc_ser_size_packed(m2 * d_hat, zb.nbits_z2);        // vec_zz_pX, centered

    len_Pi =    len_valid + len_t_A + len_t_y + len_t_g +
                len_z_3 + len_h + len_t + len_f0 + len_c + len_z_1 + len_z_2;
    // cout << "  Size Pi:  " << len_Pi << " Bytes" << endl; 
    
    #ifdef VERBOSE
    size_t len_u = calc_ser_size_poly_minbyte(d0, nbits0);    
    cout << "  Size Rho1: " << (len_u + len_Pi) << " Bytes" << endl; 
    #endif
        
    // Allocate a vector of bytes to store the proof Pi
    *Pi_ptr = new uint8_t[len_Pi]; 

    b3 = 0;

    // 8. while (b3 == 0 ∧ idx < N) do
    while((b3 == 0) && (idx < N1))
    {    
        // 9. Increment idx
        idx = idx + 1;
        // cout << "idx = " << idx << endl;
        
        // 10. Random generation of s_2 ∈ R^^(m2)_(q_hat) 
        s_2.SetLength(m2);

        for(i=0; i<m2; i++)
        {
            s_2[i].SetLength(d_hat);

            for(j=0; j<d_hat; j++)
            {
                // s_2[i][j] = conv<zz_p>( RandomBnd(3) - 1 );
                SetCoeff( s_2[i], j, conv<zz_p>( RandomBnd(3) - 1 ) );
                // NOTE: uniform distribution on ternary polynomials chi, that sample coeffs from {-1,0,1} mod q1_hat
            }
        }

        // 11. t_A = A_1*s_1 + A_2*s_2,  t_A ∈ R^^(n)_(q_hat)
        Pi.t_A.SetLength(n);
        
        for(i=0; i<n; i++)
        {
            Pi.t_A[i] = poly_mult_hat(crs[0][i], s_1) + poly_mult_hat(crs[1][i], s_2);
        }
        
        // 12. Random generation of y_3 ∈ R^^(256/d_hat)_(q_hat)
        y_3.SetLength(n256);

        for(i=0; i<n256; i++)
        {
            polySampler_hat(y_3[i], s3_goth_d);
        }

        // 13. t_y = B_y*s2 + y3,  t_y ∈ R^^(256/d_hat)_(q_hat)
        Pi.t_y.SetLength(n256);
        
        for(i=0; i<n256; i++)
        {
            Pi.t_y[i] = poly_mult_hat(crs[2][i], s_2) + y_3[i];
        }

        // 14. a1 ← (t_A, t_y)
        Pi_bytes = *Pi_ptr;
        // NOTE: copy the initial status structure, already initialized with (crs, x) before row 8        
        state = Hash_Copy(state0);        

        // Initialize Pi with a flag to identify an invalid proof
        Pi.valid = 0;
        Pi_bytes[0] = 0;
        Pi_bytes += len_valid;

        // Serialize (t_A, t_y) in the proof Pi and Hash a_1 ← (t_A, t_y)
        if (!pack_vec_poly_zz_pX(Pi_bytes, len_t_A, n, d_hat, nbits, PACK_UNIFORM, Pi.t_A))
        {
            throw std::logic_error("Prove_Com: cannot serialize t_A");
        }
        Hash_Update(state, Pi_bytes, len_t_A);
        Pi_bytes += len_t_A;
        if (!pack_vec_poly_zz_pX(Pi_bytes, len_t_y, n256, d_hat, nbits, PACK_UNIFORM, Pi.t_y))
        {
            throw std::logic_error("Prove_Com: cannot serialize t_y");
        }
        Hash_Update(state, Pi_bytes, len_t_y);
        Pi_bytes += len_t_y;


        // 15. (R_goth_0, R_goth_1) = H(crs, x, a1, 1)
        // 16. R_goth = R_goth_0 - R_goth_1
        HCom1(R_goth, state, m1);
        // NOTE: R_goth ∈ {-1, 0, 1}^(256 x m_1*d_hat) ⊂ Z^(256 x m_1*d_hat)_(q_hat)
        //       equivalent to (R_goth_0 - R_goth_1) in BLNS

        // 17. coeffs_y3 ← Coeffs(y_3),   coeffs_y3 ∈ Z^(256)_(q_hat)   
        CoeffsHat(coeffs_y3, y_3, n256);
        
        // 18.  z_3 = y_3 + R_goth*s,   z_3 ∈ Z^(256)_(q_hat)
        coeffs_R_goth_mult_s1.SetLength(256);
        Pi.z_3.SetLength(256);
        // NOTE: This equation is performed in Z not in polynomials, needing Coeffs() transformation of y_3, R_goth, and s_1

        for(i=0; i<256; i++)
        {
            coeffs_R_goth_mult_s1[i] = R_goth[i] * s;
            // NOTE: this term corresponds to InnerProduct(result, R_goth[i], s);

            Pi.z_3[i] = coeffs_y3[i] + coeffs_R_goth_mult_s1[i];            
        }
        
        // 19. b3 ← Rej (z_3, R_goth * s, s3_goth, M_3),    b3 ∈ {0, 1}
        b3 = Rej_v_zzp(Pi.z_3, coeffs_R_goth_mult_s1, q1_hat, s3_goth, M_3);

        // Extra abort (as in LNP22): z_3 is output only if ||z_3||^2 <= B_goth_3^2,
        // i.e. only if the verifier norm check passes. This also guarantees that
        // z_3 fits in its fixed-width encoding (nbits_z3 bits per coefficient).
        if ((b3 == 1) && (Norm2m(Pi.z_3, q1_hat) > zb.B2_3))
        {
            b3 = 0;
        }

    } // End of while loop (row 8)


    // 20. Random generation of g ∈ R^^(tau)_(q_hat)
    g.SetLength(tau_Com);

    for(i=0; i<tau_Com; i++)
    {
        g[i] = random_zz_pX(d_hat);            
        // g[i][0] = 0;
        SetCoeff(g[i], 0, 0);     
        // NOTE: the constant term of g[i] (x^0) must be zero 
    }

    
    // 21. t_g = B_g*s2 + g,  t_g ∈ R^^(tau)_(q_hat)
    Pi.t_g.SetLength(tau_Com);

    for(i=0; i<tau_Com; i++)
    {
        Pi.t_g[i] = poly_mult_hat(crs[3][i], s_2) + g[i];
    }

    
    // 22. a2 ← (z_3, t_g)
    if (b3 == 1)
    {
        if (!pack_vec_zz_p(Pi_bytes, len_z_3, 256, zb.nbits_z3, PACK_CENTERED, Pi.z_3))
        {
            throw std::logic_error("Prove_Com: z_3 does not fit in its encoding");
        }
    }
    // NOTE: if b3 == 0 (idx reached N1) the proof is invalid and z_3 is not serialized
    Hash_Update(state, Pi_bytes, len_z_3);
    Pi_bytes += len_z_3;
    if (!pack_vec_poly_zz_pX(Pi_bytes, len_t_g, tau_Com, d_hat, nbits, PACK_UNIFORM, Pi.t_g))
    {
        throw std::logic_error("Prove_Com: cannot serialize t_g");
    }
    Hash_Update(state, Pi_bytes, len_t_g);
    Pi_bytes += len_t_g;


    // 23. gamma ← H(crs, x, a1, a2, 2),   gamma ∈ Z^(tau_Com x 256+d0+1)_(q_hat)
    HCom2(gamma, state);


    // Initialize h ∈ R^^(tau)_(q_hat)
    Pi.h.SetLength(tau_Com);
    
    // Initialize e ∈ R^^(256 x 256/d_hat)_(q_hat)
    e_.SetDims(256, n256);
    // NOTE: defined as e_ to distinguish it from the Euler constant e 

    e_tmp.SetLength(256);

    for(k=0; k<256; k++)
    {
        e_tmp[k] = 0;
    }

    for(j=0; j<256; j++)
    {
        // Temporary coefficient vector to create e_j: it is a unit vector with its j-th coefficient being 1
        e_tmp[j] = 1;        

        // e_[j].SetLength(n256);
        CoeffsInvHat(e_[j], e_tmp, n256);

        // Reset the e_tmp coefficient vector
        e_tmp[j] = 0;
    }    

    // Initialize e_prime ∈ R^^(d0 x d0/d_hat)_(q_hat)
    e_prime.SetDims(d0, d_d_hat);
    e_tmp.SetLength(d0);

    for(k=0; k<d0; k++)
    {
        e_tmp[k] = 0;
    }

    for(j=0; j<d0; j++)
    {
        // Temporary coefficient vector to create e_j: it is a unit vector with its j-th coefficient being 1
        e_tmp[j] = 1;        

        // e_prime[j].SetLength(d_d_hat);
        CoeffsInvHat(e_prime[j], e_tmp, d_d_hat);

        // Reset the e_tmp coefficient vector
        e_tmp[j] = 0;
    }

    // Precompute σ(e_j), σ(p_j), σ(e′_j), σ(s_1), σ(r_j), h_part1, h_part2, h_part3
    sigma_e_.SetDims(256, n256);
    sigma_p_.SetDims(d0, m1);
    sigma_e_prime_.SetDims(d0, d_d_hat);
    sigma_s_1.SetLength(m1);
    sigma_r_.SetDims(256, m1);
    h_part1.SetLength(256); 
    h_part2.SetLength(d0);    
    
    for(j=0; j<256; j++)        
    {
        sigma_map(sigma_e_[j], e_[j], d_hat);  
    }

    for(j=0; j<256; j++)        
    {
        CoeffsInvHat(r_j, R_goth[j], m1); 
        sigma_map(sigma_r_[j], r_j, d_hat);  
        h_part1[j] = poly_mult_hat(sigma_r_[j], s_1) + poly_mult_hat(sigma_e_[j], y_3) - Pi.z_3[j];
    }

    for(j=0; j<d0; j++)        
    {
        CoeffsInvHat(p_j, P[j], m1);
        sigma_map(sigma_p_[j], p_j, d_hat);
        sigma_map(sigma_e_prime_[j], e_prime[j], d_hat);   
        h_part2[j] = poly_mult_hat(sigma_p_[j], s_1) - poly_mult_hat(sigma_e_prime_[j], u);
    }  

    sigma_map(sigma_s_1, s_1, d_hat);
    h_part3   = poly_mult_hat(sigma_s_1, s_1) + conv<zz_p>(-B_goth2);
    

    // 24. for i ∈ [τ] do
    for(i=0; i<tau_Com; i++) 
    {
        // 25. Compute h_i,   h_i ∈ R^_(q_hat)
        acc = g[i];

        for(j=0; j<256; j++)        
        {
            acc += gamma[i][j] * h_part1[j];
        }
                    
        for(j=0; j<d0; j++)        
        {
            acc += gamma[i][256+j] * h_part2[j];
        }
        
        acc += gamma[i][256+d0] * h_part3;
                
        // 26. h ← (h_1, . . . , h_τ),   h ∈ R^^(tau)_(q_hat)
        Pi.h[i] = acc;
    }

    // 27. a3 ← h,   a3 ∈ R^^(tau)_(q_hat)
    if (!pack_vec_poly_zz_pX(Pi_bytes, len_h, tau_Com, d_hat, nbits, PACK_UNIFORM, Pi.h))
    {
        throw std::logic_error("Prove_Com: cannot serialize h");
    }
    Hash_Update(state, Pi_bytes, len_h);
    Pi_bytes += len_h;

    // 28. μ ← H(crs, x, a1, a2, a3, 3),   μ ∈ R^^(tau)_(q_hat)        
    HCom3(mu, state);

    // 29. B   ← [B_y; B_g],   B ∈ R^^((256/d_hat + tau) x m2)_(q_hat)
    B.SetDims((n256 + tau_Com), m2);
    
    for(i=0; i<n256; i++) 
    {
        B[i]   = crs[2][i];
    }

    for(i=n256; i<(n256 + tau_Com); i++) 
    {
        B[i]   = crs[3][i-n256];
    }


    // 30. Definition of D_2_(2,1) ∈ R^^(m1 x m1)_(q_hat) 
    D2_2_1.SetDims(m1, m1);        
    // sum = 0;
    clear(sum);
            
    for(i=0; i<tau_Com; i++)
    {
        sum += ( mu[i] * gamma[i][256+d0] );           
    }
    
    for(i=0; i<m1; i++)
    {
        D2_2_1[i][i] = sum;
    }
    // NOTE: sum in the diagonal of D2_2_1, zeros in the rest


    // 31. Construction of d_1 ∈ R^^(2*m1+2(256/d_hat+τ))_(q_hat)
    d_1.SetLength(m1_n256_tau);

    for(i=0; i<m1_n256_tau; i++)
    {
        clear(d_1[i]);
    }

    // 1st entry of d_1 (m1 polynomials)
    acc_vec.SetLength(m1);
    
    for(i=0; i<tau_Com; i++)
    {
        // Reset acc_vec
        for(j=0; j<m1; j++)
        {        
            // acc_vec[j] = 0;
            clear(acc_vec[j]);
        }               
                
        for(j=0; j<256; j++)        
        {
            for(k=0; k<m1; k++)        
            {
                acc_vec[k] += gamma[i][j] * sigma_r_[j][k];  
            }
        }

        for(j=0; j<d0; j++)        
        {
            for(k=0; k<m1; k++)        
            {                
                acc_vec[k] += gamma[i][256+j] * sigma_p_[j][k];  
            }     
        }  
                    
        for(k=0; k<m1; k++)        
        {
            // Fill d_1 (first m1 polynomials) by accumulating mu[i]*(...sums...) 
            d_1[k] += ModPhi_hat_q( mu[i] * acc_vec[k]); 
        }               
    }

    // NOTE: skip 2nd entry of d_1 (m1 zeros)

    // 3rd entry of d_1 (256/d_hat polynomials)    
    acc_vec.SetLength(n256);
    
    for(i=0; i<tau_Com; i++)
    {
        // Reset acc_vec
        for(j=0; j<n256; j++)
        {        
            // acc_vec[j] = 0;
            clear(acc_vec[j]);
        }                     
                
        for(j=0; j<256; j++)        
        {
            for(k=0; k<n256; k++)        
            {
                acc_vec[k] += gamma[i][j] * sigma_e_[j][k];  
            }          
        }        
            
        for(k=0; k<n256; k++)        
        {
            // Fill d_1 (256/d_hat polynomials) by accumulating mu[i]*(...sums...) 
            d_1[(2*m1)+k] += ModPhi_hat_q( mu[i] * acc_vec[k]);             
        }
    } 
    
    // 4th entry of d_1 (tau_Com polynomials)    
    k = 0;

    for(i=(2*m1 + n256); i<(2*m1 + n256 + tau_Com); i++) 
    {
        d_1[i] = mu[k];
        k++;    
    }
    // NOTE: skip 5th entry of d_1 (256/d_hat + tau_Com zeros)


    // NOTE: save the pointer to the bytes already written in Pi, i.e. (t_A, t_y, z_3, t_g, h)
    Pi_bytes0 = Pi_bytes;

    // NOTE: save the current status structure of the Hash function, already updated in previous steps       
    state0 = Hash_Copy(state);


    // w is hashed but not sent in the proof: it is serialized in a separate buffer
    vector<uint8_t> w_bytes(len_w);

    // 32. while (rst == 0 ∧ idx < N) do
    while((rst == 0) && (idx < N1))
    {
        // NOTE: restore the pointer to Pi and the status structure of the Hash function
        Pi_bytes = Pi_bytes0;         
        state = Hash_Copy(state0);
        
        b1 = 0; b2 = 0;
       
        // 33. Increment idx
        idx = idx + 1;
        // cout << "idx = " << idx << endl;

        
        // 34.1 Random generation of y_1 ∈ R^^m1_(q_hat)
        y_1.SetLength(m1);
        
        for(i=0; i<m1; i++)
        {
            polySampler_hat(y_1[i], s1_goth_d);
        }
        
        // 34.2 Random generation of y_2 ∈ R^^m2_(q_hat)
        y_2.SetLength(m2);

        for(i=0; i<m2; i++)
        {
            polySampler_hat(y_2[i], s2_goth_d);
        }


        // 35. y ← (y1; σ(y1); −B*y2; σ(-B*y2)),     y ∈ R^^(2*m1 + 2*(256/d_hat + tau))_(q_hat)
        y.SetLength( m1_n256_tau );

        for(i=0; i<m1; i++) 
        {
            y[i] = y_1[i];        
        }

        sigma_map(sigma_y_1, y_1, d_hat);
        k = 0;

        for(i=m1; i<(2*m1); i++) 
        {
            y[i] = sigma_y_1[k];  
            k++;      
        }
            
        // Compute -B*y2 in a temporary vector
        tmp_vec.SetLength(n256 + tau_Com);

        for(i=0; i<(n256 + tau_Com); i++)
        {
            tmp_vec[i] = -poly_mult_hat(B[i], y_2);
        }
        
        k = 0;

        for(i=(2*m1); i<(2*m1 + n256 + tau_Com); i++) 
        {
            y[i] = tmp_vec[k]; // -B*y2
            k++; 
        }

        sigma_map(tmp_vec, tmp_vec, d_hat);
        k = 0;

        for(i=(2*m1 + n256 + tau_Com); i<( m1_n256_tau ); i++) 
        {
            y[i] = tmp_vec[k]; // σ(-B*y2)
            k++;    
        }


        // 36. w = A1*y1 + A2*y2,  w ∈ R^^(n)_(q_hat)
        Pi.w.SetLength(n);
        // NOTE: it is different from the input w (= w0, from Prove_Init)
        
        for(i=0; i<n; i++)
        {
            Pi.w[i] = poly_mult_hat(crs[0][i], y_1) + poly_mult_hat(crs[1][i], y_2);
        }

                        
        // 37. Definition of f1 ∈ R^_(q_hat)
        // 1st addend of f1, (σ(s_1)^T * D2_2_1 * y_1)
        D2_y.SetLength(m1);

        // Compute  (D2_2_1 * y_1),  m1 polynomials
        for(i=0; i<m1; i++)    
        {
            D2_y[i] = poly_mult_hat(D2_2_1[i], y_1);
        }

        // Accumulate  σ(s_1)^T * (D2_2_1 * y_1)
        f1 = poly_mult_hat(sigma_s_1, D2_y);

        // 2nd addend of f1,  (σ(y_1)^T * D2_2_1 * s_1)
        acc_vec.SetLength(m1);

        // Compute  (D2_2_1 * s_1),  m1 polynomials
        for(i=0; i<m1; i++)    
        {
            acc_vec[i] = poly_mult_hat(D2_2_1[i], s_1);
        }

        // Accumulate  σ(y_1)^T * (D2_2_1 * s_1)    
        f1 += poly_mult_hat(sigma_y_1, acc_vec);

        // 3rd addend of f1,   (d_1^T * y)
        f1 += poly_mult_hat(d_1, y);

        
        // 38. Definition of t ∈ R^_(q_hat)
        Pi.t = poly_mult_hat(crs[4][0], s_2) + f1;

        // 39. Definition of f0 ∈ R^_(q_hat)
        Pi.f0 = poly_mult_hat(sigma_y_1, D2_y) + poly_mult_hat(crs[4][0], y_2);
        // NOTE: D2_y = (D2_2_1 * y_1) was already computed in row 37 (1st addend of f1)

        // 40. a4 ← (t, w, f0)
        // NOTE: t and f0 are written in the proof, w only in w_bytes (hashed, not sent)
        if (!pack_poly_zz_pX(Pi_bytes, len_t, d_hat, nbits, PACK_UNIFORM, Pi.t))
        {
            throw std::logic_error("Prove_Com: cannot serialize t");
        }
        Hash_Update(state, Pi_bytes, len_t);
        Pi_bytes += len_t;
        if (!pack_vec_poly_zz_pX(w_bytes.data(), len_w, n, d_hat, nbits, PACK_UNIFORM, Pi.w))
        {
            throw std::logic_error("Prove_Com: cannot serialize w");
        }
        Hash_Update(state, w_bytes.data(), len_w);
        if (!pack_poly_zz_pX(Pi_bytes, len_f0, d_hat, nbits, PACK_UNIFORM, Pi.f0))
        {
            throw std::logic_error("Prove_Com: cannot serialize f0");
        }
        Hash_Update(state, Pi_bytes, len_f0);
        Pi_bytes += len_f0;

        // 41. c ← H(crs, x, a1, a2, a3, a4, 4),   c ∈ C ⊂ R^_(q_hat)
        HCom4(c, state);

        // 42. for i ∈ {1, 2} do
        // NOTE: for simplicity, next operations are duplicated with suffixes _1 and _2

        // 43. z_i ← y_i + c*s_i,   z_i ∈ R^^(m_i)_(q_hat)
        Pi.z_1.SetLength(m1);       
        c_s1.SetLength(m1);
        
        for(i=0; i<m1; i++)
        {
            c_s1[i] = ModPhi_hat_q( c * s_1[i] );
            Pi.z_1[i] = y_1[i] + c_s1[i];
        }
        
        // 44. b_i ← Rej(z_i, c*s_i, s_i_goth, M_i),   b_i ∈ {0, 1} 
        b1 = Rej_v_zzpX(Pi.z_1, c_s1, q1_hat, s1_goth, M_1);

        // NOTE: if b1 == 0, continue the while loop
        if (b1 == 0)
        {            
            rst = 0;
            continue;
        }

        
        Pi.z_2.SetLength(m2);
        c_s2.SetLength(m2);
            
        for(i=0; i<m2; i++)
        {
            c_s2[i] = ModPhi_hat_q( c * s_2[i] );
            Pi.z_2[i] = y_2[i] + c_s2[i];
        }            

        b2 = Rej_v_zzpX(Pi.z_2, c_s2, q1_hat, s2_goth, M_2);
        
        // 45. rst ← b1*b2
        rst = b1*b2;

        // Extra abort (as in LNP22): output (z_1, z_2) only if the verifier norm
        // checks pass. This also guarantees that z_1, z_2 fit in their fixed-width encodings.
        if ((rst == 1) && ((Norm2Xm(Pi.z_1, d_hat, q1_hat) > zb.B2_1) || (Norm2Xm(Pi.z_2, d_hat, q1_hat) > zb.B2_2)))
        {
            rst = 0;
        }
    
    } // End of while loop (row 32)

    delete  state0;
    delete  state;

    // 46. if rst = 1 then
    if (rst == 1)
    {
        // 47. π ← (t_A, t_y, z_3, t_g, h, t, f0, c, z_1, z_2)
        // NOTE:   (t_A, t_y, z_3, t_g, h, t, f0) already serialized in Pi_bytes
        // NOTE:   c is sent instead of w, which the verifier recomputes as A_1*z_1 + A_2*z_2 - c*t_A

        // Serialize (c, z_1, z_2) in bytes at the end of the proof Pi
        if (!pack_challenge(Pi_bytes, c))
        {
            throw std::logic_error("Prove_Com: cannot serialize c");
        }
        Pi_bytes += len_c;
        if (!pack_vec_poly_zz_pX(Pi_bytes, len_z_1, m1, d_hat, zb.nbits_z1, PACK_CENTERED, Pi.z_1))
        {
            throw std::logic_error("Prove_Com: z_1 does not fit in its encoding");
        }
        Pi_bytes += len_z_1;
        if (!pack_vec_poly_zz_pX(Pi_bytes, len_z_2, m2, d_hat, zb.nbits_z2, PACK_CENTERED, Pi.z_2))
        {
            throw std::logic_error("Prove_Com: z_2 does not fit in its encoding");
        }
        // Pi_bytes += len_z_2;
        
        // NOTE: additional flag, to identify a valid proof Pi
        Pi.valid = 1;
        (*Pi_ptr)[0] = 1;

        idx_Com = idx;
        // cout << "idx_Com = " << idx_Com << endl;

        // 48. return π
    }

    // 49. else return ⊥
    // NOTE: invalid proof, with Pi.valid = 0
}


//==============================================================================
// Verify_Com   -   Verify the Commitment (Verify^HCom_Com). 
//                  This function takes as input crs, (P, u, B_goth), and the proof π.
//                  It returns as output “reject” or “accept”.
// 
// Inputs:
// - seed_crs:      initial public seed for crs structure
// - crs:           structure crs_Com, generated by Hcrs from seed_crs
// - seed_ipk:      public seed for completing Issuer Public Key
// - (P,u,B_goth2): this triplet corresponds to x, with:
//                  P ∈ Z^[d x (m1*d_hat)]_(q_hat)
//                  u ∈ Z^(d)_(q_hat)
//                  B_goth^2 ∈ Z≥0 (it is a scalar)
// - Pi_ptr:        pointer to proof (π) data
// - idx_hid:       indexes of undisclosed attributes (hidden)
//  
// Output:
// - 0 or 1:        reject or accept 
//==============================================================================
long Verify_Com(const uint8_t* seed_crs, const CRS_t& crs, const uint8_t* seed_ipk, const mat_zz_p& P, const vec_zz_p& u0, const ZZ& B_goth2, uint8_t** Pi_ptr, const vec_UL &idx_hid)
{
    // NOTE: assuming that current modulus is q1_hat (not q0)

    ulong               i, j, k;
    Mat<zz_pX>          B, D2_2_1;
    vec_zz_pX           u, t_B, mu, z, tmp_vec, tmp_vec2, r_j, p_j;
    vec_zz_pX           d_1, acc_vec, sigma_z_1;
    zz_pX               c, c_hash, acc, sum, d_0, sum_sigma_e_u;
    Mat<zz_pX>          e_, e_prime;
    Mat<zz_pX>          sigma_r_, sigma_p_, sigma_e_, sigma_e_prime_;
    mat_zz_p            R_goth, gamma;
    vec_zz_p            e_tmp;
    zz_p                sum_z3, B_goth_p;
    ZZ                  norm2_z1, norm2_z2, norm2_z3;
    HASH_STATE_t*       state;
    size_t              len_idx_hid, len_u0, len_B_goth2, max_len;
    size_t              len_t_A, len_t_y, len_t_g, len_w, len_z_3, len_h;
    size_t              len_t, len_f0, len_z_1, len_z_2, len_valid, len_in, len_c; //len_Pi;
    uint8_t            *buffer, *Pi_bytes;
    vector<size_t>      lengths;
    PROOF_C_t           Pi;

    // Initialise constants and variables
    const ulong         num_idx_hid = idx_hid.length(); // number of undisclosed attributes (hidden)
    const ulong         n           = n_Com;
    const ulong         m1          = ((num_idx_hid*h0 + lr0*d0 + d_hat)/d_hat);    // m_1 for Π^Com_NIZK
    const ulong         m2          = m2_Com;                                       // m_2 for Π^Com_NIZK
    const ulong         d_d_hat     = (d0/d_hat);
    const ulong         n256        = (256/d_hat);
    const ulong         m1_n256_tau = 2*m1 + 2*(n256 + tau_Com);
    const int           nbits       = ceil(log2(conv<double>(q1_hat-1)));

    // Squared norm bounds B_goth_i^2 on z_1, z_2, z_3 and bit widths of their encodings
    // NOTE: computed by Com_z_bounds, shared with the prover
    COM_Z_BOUNDS_t zb;
    Com_z_bounds(zb, B_goth2, m1, m2);
    const ZZ& B_goth2_1 = zb.B2_1;
    const ZZ& B_goth2_2 = zb.B2_2;
    const ZZ& B_goth2_3 = zb.B2_3;


    // 1. Retrieve from crs_Com
    // A_1     = crs[0];    // ∈ (R^_q^)^(n x m1)
    // A_2     = crs[1];    // ∈ (R^_q^)^(n x m2)
    // B_y     = crs[2];    // ∈ (R^_q^)^(256/d^ x m2)
    // B_g     = crs[3];    // ∈ (R^_q^)^(tau_Com x m2)
    // b       = crs[4][0]; // ∈ (R^_q^)^(m2)         NOTE: b in crs is a (1 x m_2) matrix

    // 2. Retrieve (P, u, B_goth) ← x
    // NOTE: (P, u0, B_goth) already provided as inputs

    // Convert u0 ∈ Z^(d)_(q_hat) to u ∈ R^^(d/d_hat)_(q_hat), needed at row 19
    CoeffsInvHat(u, u0, d_d_hat);
    
    // Initialize the custom Hash function with (crs, x)
    // NOTE: using seed_crs, seed_ipk, idx_hid, instead of crs, P to speedup Hash_Init        
    // len_seed  = SEED_LEN;                                        // uint8*    - 32 bytes
    len_idx_hid  = calc_ser_size_vec_UL(num_idx_hid);               // uint8*    - |idx_hid| bytes
    len_u0       = calc_ser_size_vec_zz_p_minbyte(d0, nbits);       // vec_zz_p
    len_B_goth2  = calc_ser_size_ZZ();                              // ZZ (long) - 8 bytes
    // cout << "  Size Hash_Init: " << (SEED_LEN + SEED_LEN + len_idx_hid + len_u0 + len_B_goth2) << " Bytes" << endl; 

    lengths = {len_idx_hid, len_u0, len_B_goth2};
    max_len = *max_element(begin(lengths), end(lengths)); 
    buffer = new uint8_t[max_len]; 

    state = Hash_Init(seed_crs, SEED_LEN);
    Hash_Update(state, seed_ipk, SEED_LEN);
    serialize_vec_UL(buffer, len_idx_hid, num_idx_hid, idx_hid);
    Hash_Update(state, buffer, len_idx_hid);
    serialize_minbyte_vec_zz_p(buffer, len_u0, d0, nbits, u0);
    Hash_Update(state, buffer, len_u0);
    serialize_ZZ(buffer, len_B_goth2, B_goth2);
    Hash_Update(state, buffer, len_B_goth2);
         
    delete[] buffer;


    // 3. P ← [P1,  0_(d × d_hat)],   P ∈ Z^[d x (|idx_hid|·h + ℓr·d + d_hat]_(q_hat)    
    // NOTE: zero padding of P already done in I_VerCred

    // 4. (t_A, t_y, z_3, t_g, h, t, w, f0, z_1, z_2) ← π

    // Compute the number of bytes for each component of the proof Pi (bit-packed, same layout as Prove_Com)
    len_valid = 1;                                                  // uint8     - 1 byte
    len_t_A = calc_ser_size_packed(n * d_hat, nbits);               // vec_zz_pX
    len_t_y = calc_ser_size_packed(n256 * d_hat, nbits);            // vec_zz_pX
    len_t_g = calc_ser_size_packed(tau_Com * d_hat, nbits);         // vec_zz_pX
    len_w   = calc_ser_size_packed(n * d_hat, nbits);               // vec_zz_pX, recomputed (NOT in Pi)
    len_z_3 = calc_ser_size_packed(256, zb.nbits_z3);               // vec_zz_p,  centered
    len_h   = calc_ser_size_packed(tau_Com * d_hat, nbits);         // vec_zz_pX
    len_t   = calc_ser_size_packed(d_hat, nbits);                   // zz_pX
    len_f0  = calc_ser_size_packed(d_hat, nbits);                   // zz_pX
    len_c   = calc_ser_size_challenge();                            // challenge c
    len_z_1 = calc_ser_size_packed(m1 * d_hat, zb.nbits_z1);        // vec_zz_pX, centered
    len_z_2 = calc_ser_size_packed(m2 * d_hat, zb.nbits_z2);        // vec_zz_pX, centered

    // Deserialize the proof Pi
    Pi_bytes = *Pi_ptr;
    Pi.valid = (long)(Pi_bytes[0]);
    Pi_bytes += len_valid;

    // Check if Pi contains a valid proof   
    if (Pi.valid != 1)
    {
        cout << "ERROR! Pi does not contain a valid proof" << endl;
        return 0;
    }
    
    // NOTE: every decoder rejects non-canonical encodings (values >= q1_hat,
    //       c coefficients > xi0, non-zero padding bits)
    bool decoded = true;
    decoded = decoded && unpack_vec_poly_zz_pX(Pi.t_A, n, d_hat, nbits, PACK_UNIFORM, Pi_bytes, len_t_A);
    Pi_bytes += len_t_A;
    decoded = decoded && unpack_vec_poly_zz_pX(Pi.t_y, n256, d_hat, nbits, PACK_UNIFORM, Pi_bytes, len_t_y);
    Pi_bytes += len_t_y;
    decoded = decoded && unpack_vec_zz_p(Pi.z_3, 256, zb.nbits_z3, PACK_CENTERED, Pi_bytes, len_z_3);
    Pi_bytes += len_z_3;
    decoded = decoded && unpack_vec_poly_zz_pX(Pi.t_g, tau_Com, d_hat, nbits, PACK_UNIFORM, Pi_bytes, len_t_g);
    Pi_bytes += len_t_g;
    decoded = decoded && unpack_vec_poly_zz_pX(Pi.h, tau_Com, d_hat, nbits, PACK_UNIFORM, Pi_bytes, len_h);
    Pi_bytes += len_h;
    decoded = decoded && unpack_poly_zz_pX(Pi.t, d_hat, nbits, PACK_UNIFORM, Pi_bytes, len_t);
    Pi_bytes += len_t;
    decoded = decoded && unpack_poly_zz_pX(Pi.f0, d_hat, nbits, PACK_UNIFORM, Pi_bytes, len_f0);
    Pi_bytes += len_f0;
    decoded = decoded && unpack_challenge(c, Pi_bytes);
    Pi_bytes += len_c;
    decoded = decoded && unpack_vec_poly_zz_pX(Pi.z_1, m1, d_hat, zb.nbits_z1, PACK_CENTERED, Pi_bytes, len_z_1);
    Pi_bytes += len_z_1;
    decoded = decoded && unpack_vec_poly_zz_pX(Pi.z_2, m2, d_hat, zb.nbits_z2, PACK_CENTERED, Pi_bytes, len_z_2);
    // Pi_bytes += len_z_2;

    if (!decoded)
    {
        cout << "ERROR! Pi is not correctly encoded" << endl;
        delete  state;
        return 0;
    }

    
    // 5. a1 ← (t_A, t_y) 
    Pi_bytes = *Pi_ptr + len_valid;
    len_in =    len_t_A + len_t_y;
    Hash_Update(state, Pi_bytes, len_in);
    Pi_bytes += len_in;


    // 6. a2 ← (z_3, t_g)    
    // 7. a3 ← h    
    // 8. a4 ← (t, w, f0)

    // 9. (R_goth_0, R_goth_1) = H(crs, x, a1, 1)    
    // 10. R_goth = R_goth_0 - R_goth_1
    HCom1(R_goth, state, m1);
    // NOTE: R_goth ∈ {-1, 0, 1}^(256 x m_1*d_hat) ⊂ Z^(256 x m_1*d_hat)_(q_hat)
    //       equivalent to (R_goth_0 - R_goth_1) in BLNS

    // 11. gamma ← H(crs, x, a1, a2, 2),   gamma ∈ Z^(tau_Com x 256+d0+1)_(q_hat)
    len_in = len_z_3 + len_t_g;
    Hash_Update(state, Pi_bytes, len_in);
    Pi_bytes += len_in;
    HCom2(gamma, state);

    // 12. μ ← H(crs, x, a1, a2, a3, 3),   μ ∈ R^^(tau)_(q_hat)        
    Hash_Update(state, Pi_bytes, len_h);
    Pi_bytes += len_h;
    HCom3(mu, state);

    // 13. c ← H(crs, x, a1, a2, a3, a4, 4),   c ∈ C ⊂ R^_(q_hat)
    // NOTE: w is not in the proof. It is recomputed from the received challenge c as
    //           w = A_1*z_1 + A_2*z_2 - c*t_A
    //       and c is accepted only if c == H(..., (t, w, f0), 4).
    //       This replaces the third condition A_1*z_1 + A_2*z_2 == w + c*t_A (20.3).
    Pi.w.SetLength(n);

    for(i=0; i<n; i++)
    {
        Pi.w[i] = poly_mult_hat(crs[0][i], Pi.z_1) + poly_mult_hat(crs[1][i], Pi.z_2) - ModPhi_hat_q( c * Pi.t_A[i] );
    }

    vector<uint8_t> w_bytes(len_w);

    if (!pack_vec_poly_zz_pX(w_bytes.data(), len_w, n, d_hat, nbits, PACK_UNIFORM, Pi.w))
    {
        cout << "ERROR! Cannot serialize w" << endl;
        delete  state;
        return 0;
    }

    // a4 ← (t, w, f0):  t and f0 are contiguous in Pi_bytes, w is in w_bytes
    Hash_Update(state, Pi_bytes, len_t);
    Hash_Update(state, w_bytes.data(), len_w);
    Hash_Update(state, Pi_bytes + len_t, len_f0);
    HCom4(c_hash, state);

    // Free the Hash state
    delete  state;

    if (c_hash != c)
    {
        cout << "Challenge check failed!" << endl;
        return 0;
    }
    // delete[] (*Pi_ptr);


    // 14. B   ← [B_y; B_g],   B ∈ R^^((256/d_hat + tau) x m2)_(q_hat)
    B.SetDims((n256 + tau_Com), m2);

    // 15. t_B ← [t_y; t_g],   t_B ∈ R^^(256/d_hat + tau)_(q_hat)
    t_B.SetLength(n256 + tau_Com);

    for(i=0; i<n256; i++) 
    {
        B[i]   = crs[2][i];
        t_B[i] = Pi.t_y[i];
    }

    for(i=n256; i<(n256 + tau_Com); i++) 
    {
        B[i]   = crs[3][i-n256];
        t_B[i] = Pi.t_g[i-n256];
    }
    

    // 16. z ← (z_1; σ(z_1); (c*t_B − B*z_2); σ(c*t_B − B*z_2)),     z ∈ R^^(2*m1 + 2*(256/d_hat + tau))_(q_hat)
    z.SetLength( m1_n256_tau ); 

    for(i=0; i<m1; i++) 
    {
        z[i] = Pi.z_1[i]; // z_1
    }

    sigma_map(sigma_z_1, Pi.z_1, d_hat);
    k = 0;

    for(i=m1; i<(2*m1); i++) 
    {
        z[i] = sigma_z_1[k]; // σ(z_1)
        k++;      
    }

    // Compute (c*t_B − B*z_2) in a temporary vector
    tmp_vec.SetLength(n256 + tau_Com);
    
    for(i=0; i<(n256 + tau_Com); i++)
    {
        tmp_vec[i] = ModPhi_hat_q( c * t_B[i] ) - poly_mult_hat(B[i], Pi.z_2);
    }
    
    k = 0;

    for(i=(2*m1); i<(2*m1 + n256 + tau_Com); i++) 
    {
        z[i] = tmp_vec[k]; // (c*t_B − B*z_2)
        k++; 
    }

    // Compute σ(c*t_B − B*z_2) in a temporary vector
    sigma_map(tmp_vec2, tmp_vec, d_hat); 
    k = 0;

    for(i=(2*m1 + n256 + tau_Com); i<(m1_n256_tau); i++)  
    {
        z[i] = tmp_vec2[k]; // σ(c*t_B − B*z_2)   
        k++;    
    }


    // 17. Definition of D_2_(2,1) ∈ R^^(m1 x m1)_(q_hat) 
    D2_2_1.SetDims(m1, m1);        
    // sum = 0;
    clear(sum);
            
    for(i=0; i<tau_Com; i++)
    {
        sum += ( mu[i] * gamma[i][256+d0] );           
    }

    for(i=0; i<m1; i++)
    {
        D2_2_1[i][i] = sum;
    }
    // NOTE: sum in the diagonal of D2_2_1, zeros in the rest

    
    // Initialize e ∈ R^^(256 x 256/d_hat)_(q_hat)
    e_.SetDims(256, n256);
    // NOTE: defined as e_ to distinguish it from the Euler constant e 

    e_tmp.SetLength(256);

    for(k=0; k<256; k++)
    {
        e_tmp[k] = 0;
    }

    for(j=0; j<256; j++)
    {
        // Temporary coefficient vector to create e_j: it is a unit vector with its j-th coefficient being 1
        e_tmp[j] = 1;        

        // e_[j].SetLength(n256);
        CoeffsInvHat(e_[j], e_tmp, n256);

        // Reset the e_tmp coefficient vector
        e_tmp[j] = 0;
    }    

    // Initialize e_prime ∈ R^^(d0 x d0/d_hat)_(q_hat)
    e_prime.SetDims(d0, d_d_hat);
    e_tmp.SetLength(d0);

    for(k=0; k<d0; k++)
    {
        e_tmp[k] = 0;
    }

    for(j=0; j<d0; j++)
    {
        // Temporary coefficient vector to create e_j: it is a unit vector with its j-th coefficient being 1
        e_tmp[j] = 1;        

        // e_prime[j].SetLength(d_d_hat);
        CoeffsInvHat(e_prime[j], e_tmp, d_d_hat);

        // Reset the e_tmp coefficient vector
        e_tmp[j] = 0;
    }
    
    // Precompute σ(r_j), σ(p_j), σ(e_j), σ(e′_j) 
    sigma_r_.SetDims(256, m1);          
    sigma_e_.SetDims(256, n256);
    sigma_p_.SetDims(d0, m1);
    sigma_e_prime_.SetDims(d0, d_d_hat);
    
    for(j=0; j<256; j++)        
    {
        CoeffsInvHat(r_j,  R_goth[j], m1);
        sigma_map(sigma_r_[j], r_j, d_hat);
        sigma_map(sigma_e_[j], e_[j], d_hat);  
    }

    for(j=0; j<d0; j++)        
    {
        CoeffsInvHat(p_j, P[j], m1);
        sigma_map(sigma_p_[j], p_j, d_hat);
        sigma_map(sigma_e_prime_[j], e_prime[j], d_hat);            
    }

    
    // 18. Construction of d_1 ∈ R^^(2*m1+2(256/d_hat+τ))_(q_hat)
    d_1.SetLength(m1_n256_tau);

    for(i=0; i<m1_n256_tau; i++)
    {
        clear(d_1[i]);
    }    

    // 1st entry of d_1 (m1 polynomials)
    acc_vec.SetLength(m1);
    
    for(i=0; i<tau_Com; i++)
    {
        // Reset acc_vec
        for(j=0; j<m1; j++)
        {        
            // acc_vec[j] = 0;
            clear(acc_vec[j]);
        }               
                
        for(j=0; j<256; j++)        
        {
            for(k=0; k<m1; k++)        
            {
                acc_vec[k] += gamma[i][j] * sigma_r_[j][k];  
            }
        }

        for(j=0; j<d0; j++)        
        {
            for(k=0; k<m1; k++)        
            {                
                acc_vec[k] += gamma[i][256+j] * sigma_p_[j][k];  
            }     
        }  
                    
        for(k=0; k<m1; k++)        
        {
            // Fill d_1 (first m1 polynomials) by accumulating mu[i]*(...sums...) 
            d_1[k] += ModPhi_hat_q( mu[i] * acc_vec[k]); 
        }               
    }

    // NOTE: skip 2nd entry of d_1 (m1 zeros)

    // 3rd entry of d_1 (256/d_hat polynomials)    
    acc_vec.SetLength(n256);
  
    for(i=0; i<tau_Com; i++)
    {
        // Reset acc_vec
        for(j=0; j<n256; j++)
        {        
            // acc_vec[j] = 0;
            clear(acc_vec[j]);
        }                     
                
        for(j=0; j<256; j++)        
        {
            for(k=0; k<n256; k++)        
            {
                acc_vec[k] += gamma[i][j] * sigma_e_[j][k];  
            }          
        }        
            
        for(k=0; k<n256; k++)        
        {
            // Fill d_1 (256/d_hat polynomials) by accumulating mu[i]*(...sums...) 
            d_1[(2*m1)+k] += ModPhi_hat_q( mu[i] * acc_vec[k]);             
        }
    }
    
    // 4th entry of d_1 (tau_Com polynomials)    
    k = 0;

    for(i=(2*m1 + n256); i<(2*m1 + n256 + tau_Com); i++) 
    {
        d_1[i] = mu[k];
        k++;    
    }
    // NOTE: skip 5th entry of d_1 (256/d_hat + tau_Com zeros)


    // 19. Definition of d_0 ∈ R^_(q_hat)
    clear(d_0);
    // NOTE: d_0, not d0 parameter

    B_goth_p = conv<zz_p>(B_goth2);

    for(i=0; i<tau_Com; i++)
    {            
        sum_z3 = 0;
        
        for(j=0; j<256; j++)
        {
            sum_z3 += gamma[i][j] * Pi.z_3[j];
        }
            
        clear(sum_sigma_e_u);
        
        for(j=0; j<d0; j++)
        {
            sum_sigma_e_u += gamma[i][256+j] * poly_mult_hat(sigma_e_prime_[j], u);        
        }
    
        d_0 = d_0 - ModPhi_hat_q( mu[i] * ( sum_z3 + sum_sigma_e_u + gamma[i][256+d0] * B_goth_p + Pi.h[i] )); 
    }


    // 20.  if one of the 4 conditions below does not hold, then return 0
       
    // Compute ||z_i||^2, squared Euclidean norm of each z_i
    norm2_z1 = Norm2Xm(Pi.z_1, d_hat, q1_hat);
    norm2_z2 = Norm2Xm(Pi.z_2, d_hat, q1_hat);
    norm2_z3 = Norm2m( Pi.z_3, q1_hat );
    // NOTE: norms computed using values in {-(q-1)/2, ..., (q-1)/2}


    // 20.1 First condition: ||z_1|| ≤ B_goth_1, ||z_2|| ≤ B_goth_2, ||z_3|| ≤ B_goth_3
    // NOTE: equations in ZZ, with squared norms and thresholds
    if ( norm2_z1 > B_goth2_1)
    { 
        cout << "First condition failed - Invalid z_1 norm!" << endl; 
        return 0;
    }

    if ( norm2_z2 > B_goth2_2)
    { 
        cout << "First condition failed - Invalid z_2 norm!" << endl; 
        return 0;
    }

    if ( norm2_z3 > B_goth2_3)
    { 
        cout << "First condition failed - Invalid z_3 norm!" << endl; 
        return 0;
    }


    // 20.2 Second condition: h˜_i == 0 for i ∈ [τ] 
    // NOTE: equations in R^^_(q_hat)
    for(i=0; i<tau_Com; i++)
    {
        if ( coeff(Pi.h[i], 0) != 0 )
        {
            cout << "Second condition failed!" << endl; 
            // cout <<  "h = " << Pi.h << endl;
            return 0;
        }
    }


    // 20.3 Third condition: A_1*z_1 + A_2*z_2 == w + c*t_A
    // NOTE: implied by the challenge check in step 13, since w is defined there
    //       as A_1*z_1 + A_2*z_2 - c*t_A and c == H(..., w, ...) was verified


    // 20.4 Fourth condition: σ(z_1)^T*D2_2_1*z_1 + c*d_1^T*z + c^2*d_0 − (c*t − b^T*z_2) == f0 
    // NOTE: equations in R^^_(q_hat)
    
    // 1st addend σ(z_1)^T * (D2_2_1 * z_1)
    // Compute  (D2_2_1 * z_1),  m1 polynomials
    acc_vec.SetLength(m1);
    
    for(i=0; i<m1; i++)    
    {
        acc_vec[i] = poly_mult_hat(D2_2_1[i], Pi.z_1);
    }

    // Accumulate  σ(z_1)^T * (D2_2_1 * z_1)    
    acc = poly_mult_hat(sigma_z_1, acc_vec);
    
    // 2nd addend (c * d_1^T * z)
    acc_vec.SetLength(m1_n256_tau);
    // Compute  (c * d_1^T),  (2*m1 + 2*(256/d_hat + tau_Com)) polynomials
    for(i=0; i<m1_n256_tau; i++)    
    {
        acc_vec[i] = ModPhi_hat_q( c * d_1[i] );
    }

    // Accumulate  (c * d_1^T) * z 
    acc += poly_mult_hat(acc_vec, z);   
    
    // 3rd addend (c^2 * d_0)
    acc += ModPhi_hat_q( ModPhi_hat_q( sqr(c) ) * d_0 );
      
    // 4rd addend −(c*t − b^T * z_2)
    acc -= ( ModPhi_hat_q( c * Pi.t ) - poly_mult_hat(crs[4][0], Pi.z_2) );
    
    if (acc != Pi.f0)
    {
        cout << "Fourth condition failed!" << endl; 
        return 0;
    }

    // cout << "# Verify_Com: OK!" << endl;


    // 21. else, return 1
    return 1;
}