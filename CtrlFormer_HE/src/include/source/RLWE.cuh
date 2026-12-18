#include "include.cuh"
struct DecodeConfig {
    bool divide_by_n = false;
};

std::vector<std::complex<double>>
ckks_decode_from_poly_coeffs(const std::vector<double>& coeffs, DecodeConfig cfg = {}) {
    const size_t n = coeffs.size();
    assert((n & (n - 1)) == 0 && "n must be power of two");
    const size_t slot_count = n / 2;

    // 2n-th primitive root: zeta = exp(pi i / n)
    const double PI = std::acos(-1.0);
    const std::complex<double> zeta = std::exp(std::complex<double>(0, PI / (double)n));

    
    std::vector<std::complex<double>> base(slot_count);
    for (size_t i = 0; i < slot_count; ++i) {
        base[i] = std::pow(zeta, (double)(2 * i + 1));
    }

    
    std::vector<std::complex<double>> slots(slot_count, {0.0, 0.0});
    for (size_t i = 0; i < slot_count; ++i) {
        std::complex<double> acc = 0.0;
        std::complex<double> pow_x = 1.0; 
        const std::complex<double> x = base[i];
        for (size_t k = 0; k < n; ++k) {
            acc += coeffs[k] * pow_x;
            pow_x *= x;
        }
        slots[i] = acc;
    }

    if (cfg.divide_by_n) {
        const double inv_n = 1.0 / (double)n;
        for (auto &z : slots) z *= inv_n;
    }
    return slots;
}

inline void modq_poly_large(vector<u_int64_t> &a, int n, int64_t q) {
  
  // INPUT: polynomial a, modulus q
  // OUTPUT: (modified) a mod q, stored in a

  for (int i = 0; i < n; ++i) {

    if(a[i]<0){
      int64_t temp = -1 * a[i];
      a[i] += q*(temp/q+1);
    }

    if(a[i] >= q){
      a[i] -= q*(a[i]/q);
    }

    if(a[i] > (q-1)/2){
      a[i] -=q;
    }

  }
  
}

// Addition between polynomials
 extern void add_poly(vector<u_int64_t> &a, const vector<u_int64_t> & b, int n, int64_t q) {
  // INPUT: polynomials a and b, modulus q
  // OUTPUT: (a + b) mod q, stored in a
  for(int i = 0 ; i < n ; ++i){
    a[i] += b[i];
  }
  // mod q
  modq_poly_large(a,n, q);

}

extern vector<u_int64_t> mul_poly( const vector<u_int64_t>& aa, const vector<u_int64_t>& bb,int n, int64_t q) {
  vector<u_int64_t> c(n,0);
  for(int i = 0 ; i <n ; ++i){
    for(int j = 0 ; j < n ; ++j){
      if(i+j < n){
        c[i+j] += aa[i]*bb[j];
      }
      else{
        c[i+j-n] -= aa[i]*bb[j];
      }
    }
  }
  modq_poly_large(c,n,q);
  return c;
}

// // RLWE Decryption algorithm  
// // INPUT: dimension n, modulus q, RLWE key s, RLWE ciphertext ct (a, b)
// // OUTPUT: polynomial (1/alpha)(b + a * s)
// extern vector<double> RLWE64_Dec(int n, int64_t q, double alpha, const vector<u_int64_t> & s, const vector<vector<u_int64_t>> & ct) {
//   //compute as
//   vector<u_int64_t> as = mul_poly(s, ct[0],n,q);
//   //compute b+as
//   add_poly(as, ct[1],n,q);

//   vector<double> output(n);

//   //(1/alpha)*as
//   for(int i = 0 ; i < n ; ++i){
//     output[i] = (1.0/alpha)*(double)as[i] ;
//   }

//   return output;
// }


static inline uint64_t add_mod(uint64_t a, uint64_t b, uint64_t q) {
    uint64_t c = a + b;
    return c >= q ? c - q : c;
}

static inline uint64_t sub_mod(uint64_t a, uint64_t b, uint64_t q) {
    return a >= b ? (a - b) : (a + q - b);
}


static inline uint64_t mul_mod_u64(uint64_t a, uint64_t b, uint64_t q) {
    __uint128_t p = ( __uint128_t) a * b;
    return (uint64_t)(p % q);
}


static std::vector<uint64_t>
negacyclic_mul(const std::vector<uint64_t>& a,
               const std::vector<uint64_t>& s,
               int n, uint64_t q) {
    assert((int)a.size()==n && (int)s.size()==n);
    std::vector<uint64_t> c(n, 0);

    for (int i = 0; i < n; ++i) {
        uint64_t acc = 0; 
        for (int j = 0; j < n; ++j) {
            int k = i - j;
            
            uint64_t ak;
            if (k >= 0) {
                ak = a[k];
            } else {
                uint64_t t = a[k + n];
                
                ak = (t == 0) ? 0 : (q - t);
            }

            // acc = acc + s[j] * ak (mod q)
            uint64_t prod = mul_mod_u64(s[j], ak, q);
            acc = add_mod(acc, prod, q);
        }
        c[i] = acc; 
    }
    return c;
}

std::vector<double> RLWE64_Dec(
    int n, uint64_t q, double scale,
    const std::vector<uint64_t> &s,               // s ∈ [0,q)
    const std::vector<std::vector<uint64_t>> &ct  
){
    assert((int)s.size()==n);
    assert(ct.size()==2 && (int)ct[0].size()==n && (int)ct[1].size()==n);

    // 1) a*s (mod x^n+1, q)
    std::vector<uint64_t> as = negacyclic_mul(ct[0], s, n, q);

    
    std::vector<uint64_t> c(n);
    for (int i = 0; i < n; ++i) {
        c[i] = add_mod(as[i], ct[1][i], q);
    }

    
    const uint64_t half_q = q >> 1;
    const double inv_scale = 1.0 / scale;
    std::vector<double> out(n);
    for (int i = 0; i < n; ++i) {
        int64_t si = (c[i] > half_q) ? (int64_t)(c[i] - q) : (int64_t)c[i];
        out[i] = (double)si;
    }
    return out;
}