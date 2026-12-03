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

#ifndef BLNS_UTILS_H
#define BLNS_UTILS_H

#include "params.h"
#include "Ternary.h"


#ifdef ENABLE_FALCON
    ZZX         int8ArrayToZZX(const vector<int8_t>& vec);
    zz_pX       uint16ArrayToZZ_pX(const vector<uint16_t>& vec);
    vector<uint16_t> vecZZtoUint16(const vec_ZZ& input);
    vector<uint8_t> convertToUint8(const ZZX& poly);
    vec_ZZ      int16ToVecZZ(const int16_t* arr, size_t len);
#endif

void        GenRandBytes(uint8_t *out, const long n);

ZZX         Phi();

ZZX         ModPhi(const ZZX& p);
zz_pX       ModPhi_q(const zz_pX& p);
ZZX         ModPhi_hat(const ZZX& p);
zz_pX       ModPhi_hat_q(const zz_pX& p);
void        ModPhi_hat_q_inplace(zz_pX& x);

void        PowerOfTwo_ModPhi_hat(ZZX& out, const ZZX& base, long exponent);

void        OGS_Ortho( mat_D&  Bt, vec_D&  Norms2, const mat_L& B ); 

void        rot(         mat_L& M,   const ZZX& f );
void        rot_T(    mat_zz_p& M, const zz_pX& f );
void        rot_vect( mat_zz_p& R, const vec_zz_pX& v );

void        CoeffsX(vec_ZZ& coeffs_x, const vec_ZZX& x, const ulong& l);
void        CoeffsInv(vec_zz_pX& x, const vec_zz_p& c, const ulong& l);
void        CoeffsInvX(vec_ZZX& x, const vec_ZZ& c, const ulong& l);
void        CoeffsHat(vec_zz_p& coeffs_x, const vec_zz_pX& x, const ulong& l);
void        CoeffsInvHat(vec_zz_pX& x, const vec_zz_p& c, const ulong& l);
void debug_check_single_shift(
    const zz_pX& a,
    const uint8_t shift,
    const bool plus,
    const long d);
void ternary_poly_mul_to(
    zz_pX& out,
    const zz_pX& polynomial,
    const TernaryCoeffStructure& ternary_vector,
    const long block,
    const long d);

void clear_poly_fixed_length(
    zz_pX& polynomial,
    const long d
);
void add_negacyclic_shift(zz_pX& out,const zz_pX& a,const uint8_t shift,const bool plus,const long d);
void beta_shift_polys(zz_pX& P_neg, zz_pX& P_pos, const vec_zz_pX& delta, const long d);
void beta_linear_forms_sum(zz_pX& out, const zz_pX& b, const zz_pX& sigma_b, const zz_pX& P_neg, const zz_pX& P_pos, const zz_p& inverse_two, zz_pX& scratch);
void        sigma_map(vec_zz_pX& N, const vec_zz_pX& M, const ulong& d);
void        sigma_map_opt(vec_zz_pX& N, const vec_zz_pX& M, const ulong& d);
void        sigma_map_opt_no_alloc(vec_zz_pX& N, const vec_zz_pX& M, const ulong& d);
void        sigma_poly(zz_pX& N, const zz_pX& M, const ulong& d);
void        sigma_vec_from_coeffs(vec_zz_pX& F, const vec_zz_p& coeffs, const zz_p& g, const ulong m, const ulong d);
void        sigma_poly_from_coeffs(zz_pX& out, const vec_zz_p& coeffs, const ulong off, const ulong d);

zz_pX       poly_mult(     const vec_zz_pX& f, const vec_zz_pX& g );
zz_pX       poly_mult_hat( const vec_zz_pX& f, const vec_zz_pX& g );
void        poly_mult_hat_opt_to(zz_pX& out,const vec_zz_pX& f,const vec_zz_pX& g, zz_pX& scratch);
void        ternary_poly_inner_product_to(zz_pX& out, const vec_zz_pX& f, const TernaryCoeffStructure& s_raw, const long d);
zz_pX       Compute_f(     const mat_zz_p& B_f, const ZZ& x );

ZZ          Norm2(         const vec_ZZ&  v );
ZZ          Norm2m(        const vec_zz_p& v, const long& q);
ZZ          Norm2X(        const vec_ZZX& v, const long& d );
ZZ          Norm2Xm(       const vec_zz_pX& v, const long& d, const long& q);
double      Norm2D(        const vec_D&   v );

double      InnerProdD(    const vec_D& a, const vec_D& b );

vec_UL      Compute_idx_hid(const vec_UL& idx_pub);

string      Get_timestamp(const bool print_timestamp);

#ifdef  USE_REVOCATION

    #include <unistd.h>        // Needed for using the sleep function

    void    Wait_till_next_min(const bool print_timestamp, const int min_interval);

#endif

#endif