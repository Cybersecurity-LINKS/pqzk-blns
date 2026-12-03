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
    vec_zz_pX           u, g;
    vec_zz_pX           mu, G_hat;
    vec_zz_pX           F_mu, L_mu, v_y2, sigma_s_1, sigma_y_1;
    vec_zz_pX           s_1, s_2, y_1, y_2, y_3;
    vec_zz_pX           c_s1, c_s2;
    zz_pX               c, h_part3, delta, f1, d1_y, b_s2, prod_poly, scratch_poly;
    zz_p                sum_z3, acc_coeff;
    RR                  alpha_i;
    Mat<zz_pX>          F_hat, L_hat;
    mat_zz_p            gamma;
    vector<TernaryCoeffStructure> R_goth(256);
    vector<zz_p*>       F_reps;
    vec_zz_p            s, coeffs_R_goth_mult_s1, coeffs_y3;
    HASH_STATE_t        state0, state;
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

    Hash_Init_To(state0, seed_crs, SEED_LEN);
    Hash_Update(&state0, seed_ipk, SEED_LEN);
    serialize_vec_UL(buffer, len_idx_hid, num_idx_hid, idx_hid);
    Hash_Update(&state0, buffer, len_idx_hid);
    serialize_minbyte_vec_zz_p(buffer, len_u0, d0, nbits, u0);
    Hash_Update(&state0, buffer, len_u0);
    serialize_ZZ(buffer, len_B_goth2, B_goth2);
    Hash_Update(&state0, buffer, len_B_goth2);
         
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
        Hash_Copy_To(state, state0);        

        // Initialize Pi with a flag to identify an invalid proof
        Pi.valid = 0;
        Pi_bytes[0] = 0;
        Pi_bytes += len_valid;

        // Serialize (t_A, t_y) in the proof Pi and Hash a_1 ← (t_A, t_y)
        if (!pack_vec_poly_zz_pX(Pi_bytes, len_t_A, n, d_hat, nbits, PACK_UNIFORM, Pi.t_A))
        {
            throw std::logic_error("Prove_Com: cannot serialize t_A");
        }
        Hash_Update(&state, Pi_bytes, len_t_A);
        Pi_bytes += len_t_A;
        if (!pack_vec_poly_zz_pX(Pi_bytes, len_t_y, n256, d_hat, nbits, PACK_UNIFORM, Pi.t_y))
        {
            throw std::logic_error("Prove_Com: cannot serialize t_y");
        }
        Hash_Update(&state, Pi_bytes, len_t_y);
        Pi_bytes += len_t_y;


        // 15. (R_goth_0, R_goth_1) = H(crs, x, a1, 1)
        // 16. R_goth = R_goth_0 - R_goth_1
        Hash1(R_goth, &state, m1);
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
            ternary_sigma_dot_raw_coeffs(acc_coeff, R_goth[i], s, m1, d_hat);
            coeffs_R_goth_mult_s1[i] = acc_coeff;
            // NOTE: this term corresponds to InnerProduct(result, R_goth[i], s), with s = Coeffs(s_1)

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
    Hash_Update(&state, Pi_bytes, len_z_3);
    Pi_bytes += len_z_3;
    if (!pack_vec_poly_zz_pX(Pi_bytes, len_t_g, tau_Com, d_hat, nbits, PACK_UNIFORM, Pi.t_g))
    {
        throw std::logic_error("Prove_Com: cannot serialize t_g");
    }
    Hash_Update(&state, Pi_bytes, len_t_g);
    Pi_bytes += len_t_g;


    // 23. gamma ← H(crs, x, a1, a2, 2),   gamma ∈ Z^(tau_Com x 256+d0+1)_(q_hat)
    HCom2(gamma, &state);


    // Initialize h ∈ R^^(tau)_(q_hat)
    Pi.h.SetLength(tau_Com);

    // NOTE: gamma is folded before the inner products (as A_hat, L_hat in Prove_ISIS).
    //       Instead of the 256 + d0 inner products
    //           h_part1[j] = σ(r_j)·s_1 + σ(e_j)·y_3 - z_3[j]      j ∈ [256]
    //           h_part2[j] = σ(p_j)·s_1 - σ(e'_j)·u                j ∈ [d0]
    //       weighted afterwards by gamma, for each i ∈ [τ] we build
    //           F_i = Σ_j gamma[i][j]·σ(r_j) + Σ_j gamma[i][256+j]·σ(p_j)      ∈ R^^(m1)_(q_hat)
    //           L_i = Σ_j gamma[i][j]·σ(e_j)                                   ∈ R^^(256/d_hat)_(q_hat)
    //           G_i = Σ_j gamma[i][256+j]·σ(e'_j)                              ∈ R^^(d0/d_hat)_(q_hat)
    //       coefficient by coefficient (no polynomial products), and then
    //           h_i = g_i + F_i·s_1 + L_i·y_3 - G_i·u - Σ_j gamma[i][j]·z_3[j] + gamma[i][256+d0]·h_part3
    //       F_i and L_i are reused for the 1st and 3rd entries of d_1 (row 31).
    F_hat.SetDims(tau_Com, m1);
    L_hat.SetDims(tau_Com, n256);
    G_hat.SetLength(d_d_hat);

    for(i=0; i<tau_Com; i++)
    {
        for(k=0; k<m1; k++)
        {
            F_hat[i][k].rep.SetLength(d_hat);
        }
    }

    // F_i, contribution of the rows of R_goth (weights gamma[i][j], j ∈ [256])
    // NOTE: R_goth rows are packed with σ already applied, so only ±gamma[i][j] is added
    //       at the non-zero positions (as for A_hat in Prove_ISIS)
    F_reps.resize(m1);

    for(i=0; i<tau_Com; i++)
    {
        for(k=0; k<m1; k++)
        {
            F_reps[k] = F_hat[i][k].rep.elts();
        }

        for(j=0; j<256; j++)
        {
            ternary_sigma_accumulate_gamma(R_goth[j], gamma[i][j], F_reps, m1);
        }
    }

    // F_i, contribution of the rows of P (weights gamma[i][256+j], j ∈ [d0])
    for(j=0; j<d0; j++)
    {
        for(i=0; i<tau_Com; i++)
        {
            sigma_vec_from_coeffs(F_hat[i], P[j], gamma[i][256+j], m1, d_hat);
        }
    }

    for(i=0; i<tau_Com; i++)
    {
        for(k=0; k<m1; k++)
        {
            F_hat[i][k].normalize();
        }
    }

    // h_part3 = σ(s_1)·s_1 - B_goth^2
    sigma_s_1.SetLength(m1);
    sigma_map(sigma_s_1, s_1, d_hat);
    h_part3   = poly_mult_hat(sigma_s_1, s_1) + conv<zz_p>(-B_goth2);

    // 24. for i ∈ [τ] do
    for(i=0; i<tau_Com; i++) 
    {
        const vec_zz_p& gamma_i = gamma[i];

        // L_i (unit vectors e_j, j ∈ [256]) and G_i (unit vectors e'_j, j ∈ [d0])
        for(k=0; k<n256; k++)
        {
            sigma_poly_from_coeffs(L_hat[i][k], gamma_i, k*d_hat, d_hat);
        }

        for(k=0; k<d_d_hat; k++)
        {
            sigma_poly_from_coeffs(G_hat[k], gamma_i, 256 + k*d_hat, d_hat);
        }

        // Σ_j gamma[i][j]·z_3[j]
        sum_z3 = 0;

        for(j=0; j<256; j++)
        {
            sum_z3 += gamma_i[j] * Pi.z_3[j];
        }

        // 25. Compute h_i,   h_i ∈ R^_(q_hat)
        poly_mult_hat_opt_to(Pi.h[i], F_hat[i], s_1, scratch_poly);

        poly_mult_hat_opt_to(prod_poly, L_hat[i], y_3, scratch_poly);
        add(Pi.h[i], Pi.h[i], prod_poly);

        poly_mult_hat_opt_to(prod_poly, G_hat, u, scratch_poly);
        sub(Pi.h[i], Pi.h[i], prod_poly);

        mul(prod_poly, h_part3, gamma_i[256+d0]);
        add(Pi.h[i], Pi.h[i], prod_poly);

        add(Pi.h[i], Pi.h[i], g[i]);
        sub(Pi.h[i], Pi.h[i], sum_z3);

        // 26. h ← (h_1, . . . , h_τ),   h ∈ R^^(tau)_(q_hat)
    }

    // 27. a3 ← h,   a3 ∈ R^^(tau)_(q_hat)
    if (!pack_vec_poly_zz_pX(Pi_bytes, len_h, tau_Com, d_hat, nbits, PACK_UNIFORM, Pi.h))
    {
        throw std::logic_error("Prove_Com: cannot serialize h");
    }
    Hash_Update(&state, Pi_bytes, len_h);
    Pi_bytes += len_h;

    // 28. μ ← H(crs, x, a1, a2, a3, 3),   μ ∈ R^^(tau)_(q_hat)        
    HCom3(mu, &state);

    // 29. B ← [B_y; B_g],   B ∈ R^^((256/d_hat + tau) x m2)_(q_hat)
    // NOTE: B = [crs[2]; crs[3]] is not built explicitly, it is only used in v_y2 (row 31).


    // 30. Definition of D_2 ∈ R^^(m1 x m1)_(q_hat) 
    // NOTE: D_2 = δ·I_m1 is diagonal, with δ = Σ_i μ_i·gamma[i][256+d0] on the diagonal.
    //       Only δ is stored, since (D_2·v)[k] = δ·v[k] (as delta_1 in Prove_ISIS).
    clear(delta);
            
    for(i=0; i<tau_Com; i++)
    {
        delta += ( mu[i] * gamma[i][256+d0] );           
    }


    // 31. d_1 ∈ R^^(2*m1+2(256/d_hat+τ))_(q_hat) is not built explicitly.
    //     Its only non-zero entries are
    //         1st entry (m1 polynomials):           F_mu = Σ_i μ_i·F_i
    //         3rd entry (256/d_hat polynomials):    L_mu = Σ_i μ_i·L_i
    //         4th entry (tau_Com polynomials):      μ
    //     (2nd and 5th entries are zero), with F_i, L_i already computed for h.
    //
    //     d_1 multiplies y = (y_1; σ(y_1); −B*y_2; σ(−B*y_2)) in f1 (row 37), so
    //         d_1^T*y = F_mu^T*y_1 + [L_mu; μ]^T*(−B*y_2) = F_mu^T*y_1 + v_y2^T*y_2,   with
    //         v_y2 = −B^T*[L_mu; μ] = −( B_y^T*L_mu + B_g^T*μ ) ∈ R^^(m2)_(q_hat)
    //     v_y2 does not depend on y_2, so it is computed once here and −B*y_2 is never
    //     computed inside the rejection loop.
    F_mu.SetLength(m1);
    L_mu.SetLength(n256);

    for(k=0; k<m1; k++)
    {
        mul(F_mu[k], mu[0], F_hat[0][k]);
    }

    for(k=0; k<n256; k++)
    {
        mul(L_mu[k], mu[0], L_hat[0][k]);
    }

    for(i=1; i<tau_Com; i++)
    {
        for(k=0; k<m1; k++)
        {
            mul(prod_poly, mu[i], F_hat[i][k]);
            add(F_mu[k], F_mu[k], prod_poly);
        }

        for(k=0; k<n256; k++)
        {
            mul(prod_poly, mu[i], L_hat[i][k]);
            add(L_mu[k], L_mu[k], prod_poly);
        }
    }

    // NOTE: sums of products of reduced polynomials (degree < 2*d_hat), reduced only once
    for(k=0; k<m1; k++)
    {
        ModPhi_hat_q_inplace(F_mu[k]);
    }

    for(k=0; k<n256; k++)
    {
        ModPhi_hat_q_inplace(L_mu[k]);
    }

    // v_y2[j] = −( Σ_k L_mu[k]·B_y[k][j] + Σ_i μ_i·B_g[i][j] ),   B_y = crs[2], B_g = crs[3]
    v_y2.SetLength(m2);

    for(j=0; j<m2; j++)
    {
        clear(v_y2[j]);

        for(k=0; k<n256; k++)
        {
            mul(prod_poly, L_mu[k], crs[2][k][j]);
            add(v_y2[j], v_y2[j], prod_poly);
        }

        for(i=0; i<tau_Com; i++)
        {
            mul(prod_poly, mu[i], crs[3][i][j]);
            add(v_y2[j], v_y2[j], prod_poly);
        }

        ModPhi_hat_q_inplace(v_y2[j]);
        NTL::negate(v_y2[j], v_y2[j]);
    }


    // NOTE: save the pointer to the bytes already written in Pi, i.e. (t_A, t_y, z_3, t_g, h)
    Pi_bytes0 = Pi_bytes;

    // NOTE: save the current status structure of the Hash function, already updated in previous steps       
    Hash_Copy_To(state0, state);

    // NOTE: b^T*s_2 (1st addend of t, row 38) does not depend on y, computed once
    poly_mult_hat_opt_to(b_s2, crs[4][0], s_2, scratch_poly);


    // w is hashed but not sent in the proof: it is serialized in a separate buffer
    vector<uint8_t> w_bytes(len_w);

    // 32. while (rst == 0 ∧ idx < N) do
    while((rst == 0) && (idx < N1))
    {
        // NOTE: restore the pointer to Pi and the status structure of the Hash function
        Pi_bytes = Pi_bytes0;         
        Hash_Copy_To(state, state0);
        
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
        // NOTE: y is not built explicitly. Only y_1 and σ(y_1) are needed: the contribution
        //       of −B*y2 to d_1^T*y is v_y2^T*y_2, with v_y2 precomputed (row 31).
        sigma_map(sigma_y_1, y_1, d_hat);


        // 36. w = A1*y1 + A2*y2,  w ∈ R^^(n)_(q_hat)
        Pi.w.SetLength(n);
        // NOTE: it is different from the input w (= w0, from Prove_Init)
        
        for(i=0; i<n; i++)
        {
            poly_mult_hat_opt_to(Pi.w[i], crs[0][i], y_1, scratch_poly);
            poly_mult_hat_opt_to(prod_poly, crs[1][i], y_2, scratch_poly);
            add(Pi.w[i], Pi.w[i], prod_poly);
        }

                        
        // 37. Definition of f1 ∈ R^_(q_hat)
        //     f1 = σ(s_1)^T*D_2*y_1 + σ(y_1)^T*D_2*s_1 + d_1^T*y
        //        = δ*(σ(s_1)^T*y_1 + σ(y_1)^T*s_1) + F_mu^T*y_1 + v_y2^T*y_2
        // 1st and 2nd addends of f1
        poly_mult_hat_opt_to(f1, sigma_s_1, y_1, scratch_poly);
        poly_mult_hat_opt_to(prod_poly, sigma_y_1, s_1, scratch_poly);
        add(f1, f1, prod_poly);
        mul(f1, f1, delta);

        // 3rd addend of f1, d_1^T*y = F_mu^T*y_1 + v_y2^T*y_2  (see row 31)
        poly_mult_hat_opt_to(d1_y, F_mu, y_1, scratch_poly);
        poly_mult_hat_opt_to(prod_poly, v_y2, y_2, scratch_poly);
        add(d1_y, d1_y, prod_poly);

        add(f1, f1, d1_y);
        ModPhi_hat_q_inplace(f1);

        
        // 38. Definition of t ∈ R^_(q_hat)
        add(Pi.t, b_s2, f1);

        // 39. Definition of f0 ∈ R^_(q_hat)
        //     f0 = σ(y_1)^T*D2_2_1*y_1 + b^T*y_2 = δ*σ(y_1)^T*y_1 + b^T*y_2
        poly_mult_hat_opt_to(Pi.f0, sigma_y_1, y_1, scratch_poly);
        mul(Pi.f0, Pi.f0, delta);
        poly_mult_hat_opt_to(prod_poly, crs[4][0], y_2, scratch_poly);
        add(Pi.f0, Pi.f0, prod_poly);
        ModPhi_hat_q_inplace(Pi.f0);

        // 40. a4 ← (t, w, f0)
        // NOTE: t and f0 are written in the proof, w only in w_bytes (hashed, not sent)
        if (!pack_poly_zz_pX(Pi_bytes, len_t, d_hat, nbits, PACK_UNIFORM, Pi.t))
        {
            throw std::logic_error("Prove_Com: cannot serialize t");
        }
        Hash_Update(&state, Pi_bytes, len_t);
        Pi_bytes += len_t;
        if (!pack_vec_poly_zz_pX(w_bytes.data(), len_w, n, d_hat, nbits, PACK_UNIFORM, Pi.w))
        {
            throw std::logic_error("Prove_Com: cannot serialize w");
        }
        Hash_Update(&state, w_bytes.data(), len_w);
        if (!pack_poly_zz_pX(Pi_bytes, len_f0, d_hat, nbits, PACK_UNIFORM, Pi.f0))
        {
            throw std::logic_error("Prove_Com: cannot serialize f0");
        }
        Hash_Update(&state, Pi_bytes, len_f0);
        Pi_bytes += len_f0;

        // 41. c ← H(crs, x, a1, a2, a3, a4, 4),   c ∈ C ⊂ R^_(q_hat)
        HCom4(c, &state);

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
    Mat<zz_pX>          B;
    vec_zz_pX           u, t_B, mu, z_B, tmp_vec, tmp_vec2;
    vec_zz_pX           sigma_z_1;
    zz_pX               c, c_hash, acc, delta, lin_acc, d_0, sum_sigma_e_u, g, prod_poly, scratch_poly;
    Mat<zz_pX>          F_hat, L_hat;
    mat_zz_p            gamma;
    vector<TernaryCoeffStructure> R_goth(256);
    vector<zz_p*>       F_reps;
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
    Hash1(R_goth, state, m1);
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
    // NOTE: z is not built explicitly. Only z_1, σ(z_1) and z_B = (c*t_B − B*z_2) are needed:
    //       the entries of d_1 that multiply σ(z_1) and σ(z_B) are zero (2nd and 5th entries of d_1, see row 18)
    sigma_map(sigma_z_1, Pi.z_1, d_hat);

    z_B.SetLength(n256 + tau_Com);

    for(i=0; i<(n256 + tau_Com); i++)
    {
        z_B[i] = ModPhi_hat_q( c * t_B[i] ) - poly_mult_hat(B[i], Pi.z_2);
    }


    // 17. Definition of D_2_(2,1) ∈ R^^(m1 x m1)_(q_hat) 
    // NOTE: D_2_(2,1) = δ·I_m1 is diagonal, with δ = Σ_i μ_i·gamma[i][256+d0] on the diagonal.
    //       Only δ is stored, since (D_2_(2,1)·v)[k] = δ·v[k].
    clear(delta);
            
    for(i=0; i<tau_Com; i++)
    {
        delta += ( mu[i] * gamma[i][256+d0] );           
    }

    
    // NOTE: gamma is folded first, as in Prove_Com. For each i ∈ [τ]:
    //           F_i = Σ_j gamma[i][j]·σ(r_j) + Σ_j gamma[i][256+j]·σ(p_j)      ∈ R^^(m1)_(q_hat)
    //           L_i = Σ_j gamma[i][j]·σ(e_j)                                   ∈ R^^(256/d_hat)_(q_hat)
    //       built coefficient by coefficient (no polynomial products, no σ(r_j), σ(p_j), σ(e_j) matrices).
    //       They give the 1st and 3rd entries of d_1 (see row 18).
    F_hat.SetDims(tau_Com, m1);
    L_hat.SetDims(tau_Com, n256);

    for(i=0; i<tau_Com; i++)
    {
        for(k=0; k<m1; k++)
        {
            F_hat[i][k].rep.SetLength(d_hat);
        }
    }

    // F_i, contribution of the rows of R_goth (weights gamma[i][j], j ∈ [256])
    // NOTE: R_goth rows are packed with σ already applied, so only ±gamma[i][j] is added
    //       at the non-zero positions (as for A_hat in Prove_ISIS)
    F_reps.resize(m1);

    for(i=0; i<tau_Com; i++)
    {
        for(k=0; k<m1; k++)
        {
            F_reps[k] = F_hat[i][k].rep.elts();
        }

        for(j=0; j<256; j++)
        {
            ternary_sigma_accumulate_gamma(R_goth[j], gamma[i][j], F_reps, m1);
        }
    }

    // F_i, contribution of the rows of P (weights gamma[i][256+j], j ∈ [d0])
    for(j=0; j<d0; j++)
    {
        for(i=0; i<tau_Com; i++)
        {
            sigma_vec_from_coeffs(F_hat[i], P[j], gamma[i][256+j], m1, d_hat);
        }
    }

    for(i=0; i<tau_Com; i++)
    {
        for(k=0; k<m1; k++)
        {
            F_hat[i][k].normalize();
        }

        for(k=0; k<n256; k++)
        {
            sigma_poly_from_coeffs(L_hat[i][k], gamma[i], k*d_hat, d_hat);
        }
    }


    // 18. d_1 ∈ R^^(2*m1+2(256/d_hat+τ))_(q_hat) is not built explicitly (as in Verify_ISIS).
    //     Its non-zero entries are Σ_i μ_i·F_i (1st), Σ_i μ_i·L_i (3rd) and μ (4th), so
    //         d_1^T*z = Σ_i μ_i·( F_i^T*z_1 + L_i^T*z_B[0..256/d_hat) + z_B[256/d_hat + i] ) =: lin_acc
    //     computed directly, without the products μ_i·F_i and μ_i·L_i.
    clear(lin_acc);

    for(i=0; i<tau_Com; i++)
    {
        // acc = F_i^T*z_1 + L_i^T*z_B[0..256/d_hat) + z_B[256/d_hat + i]
        poly_mult_hat_opt_to(acc, F_hat[i], Pi.z_1, scratch_poly);

        for(k=0; k<n256; k++)
        {
            mul(prod_poly, L_hat[i][k], z_B[k]);
            add(acc, acc, prod_poly);
        }

        add(acc, acc, z_B[n256 + i]);
        ModPhi_hat_q_inplace(acc);

        // lin_acc += μ_i·acc
        mul(prod_poly, mu[i], acc);
        add(lin_acc, lin_acc, prod_poly);
    }

    ModPhi_hat_q_inplace(lin_acc);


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
        
        // NOTE: σ(e'_l) is a monomial that lies only in block j = l / d_hat, with position l mod d_hat = k:
        // Hence the sum equals sum_j g_j * u[j], where g_j is a polynomial built directly from the
        // d_hat gamma values of block j (no polynomial products needed to form it):
        //   g_j = gamma[i][off] - sum_{k=1}^{d_hat-1} gamma[i][off+k] * X^(d_hat-k),  off = 256 + j*d_hat
        for(j=0; j<d_d_hat; j++)
        {
            sigma_poly_from_coeffs(g, gamma[i], 256 + j*d_hat, d_hat);

            mul(prod_poly, g, u[j]);
            add(sum_sigma_e_u, sum_sigma_e_u, prod_poly);
        }
        // NOTE: the block products have degree up to 2*d_hat-2, reduce mod X^d_hat + 1 before multiplying by mu[i]
        //       (ModPhi_hat_q below is a single-fold reduction, valid only for degree < 2*d_hat)
        ModPhi_hat_q_inplace(sum_sigma_e_u);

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
    
    // 1st addend σ(z_1)^T * (D2_2_1 * z_1) = δ * σ(z_1)^T * z_1
    poly_mult_hat_opt_to(acc, sigma_z_1, Pi.z_1, scratch_poly);
    mul(acc, acc, delta);
    ModPhi_hat_q_inplace(acc);

    // 2nd addend (c * d_1^T * z), 3rd addend (c^2 * d_0) and 4th addend −(c*t − b^T*z_2),
    // with only 2 products by c (as in Verify_ISIS):
    //
    //     c*lin_acc + c^2*d_0 − c*t + b^T*z_2  =  c * ( lin_acc − t + c*d_0 ) + b^T*z_2
    //
    // NOTE: lin_acc = d_1^T * z (row 18)
    mul(prod_poly, c, d_0);
    ModPhi_hat_q_inplace(prod_poly);
    add(prod_poly, prod_poly, lin_acc);
    sub(prod_poly, prod_poly, Pi.t);
    mul(prod_poly, c, prod_poly);
    ModPhi_hat_q_inplace(prod_poly);
    add(acc, acc, prod_poly);

    poly_mult_hat_opt_to(prod_poly, crs[4][0], Pi.z_2, scratch_poly);
    add(acc, acc, prod_poly);
    
    if (acc != Pi.f0)
    {
        cout << "Fourth condition failed!" << endl; 
        return 0;
    }

    // cout << "# Verify_Com: OK!" << endl;


    // 21. else, return 1
    return 1;
}