#ifndef WORDARITH_H
#define WORDARITH_H

/*
 * Global variables
*/ 

inline int dim              = 2;
inline int dim2             = 4;
inline uint64_t prime       = 29;
inline uint64_t exponent    = 2;
inline int rightdepth       = 10;
inline int leftdepth        = 10;

__extension__ using uint128 = unsigned __int128;

#include <string>
#include <tuple> // inversion numbers
#include <stdexcept>
#include <vector>
#include <array>
#include <random> // makepair
#include <bits/stdc++.h>
#include <limits>

inline uint64_t safe_pow_u64(uint64_t base, uint64_t exp) {
    uint128 acc = 1;
    uint128 b = base;
    while (exp) {
        if (exp & 1) {
            acc *= b;
            if (acc > uint128(std::numeric_limits<uint64_t>::max()))
                throw std::overflow_error("safe_pow_u64 overflow");
        }
        exp >>= 1;
        if (exp) {
            b *= b;
            if (b > uint128(std::numeric_limits<uint64_t>::max()))
                throw std::overflow_error("safe_pow_u64 overflow");
        }
    }
    return static_cast<uint64_t>(acc);
}

//inline uint64_t mod         = pow(prime,exponent);
inline uint64_t mod         = safe_pow_u64(prime, exponent);

// Re-enable matmul later on if this new version doesn't work.
template <typename T>
void matmul(std::vector<T>& A, std::vector<T>& B, std::vector<T>& C) {
    const uint128 M = static_cast<uint128>(mod);
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            uint128 acc = 0;
            for (int k = 0; k < dim; k++) {
                uint128 term = (uint128)A[i*dim + k] * (uint128)B[k*dim + j];
                acc += term % M;
                if (acc >= (M << 1)) acc %= M; // occasional reduction
            }
            C[i*dim + j] = T(acc % M);
        }
    }
}

inline void check_word_length_uint64(int length) {
    if (length < 0 || 2*length > 64) throw std::out_of_range("word length exceeds 64-bit capacity");
}

// Re-enable the other version if this doesn't work.
uint64_t invertword(uint64_t w, int wlen) {
    check_word_length_uint64(wlen);
    uint64_t newword = 0;
    for (int i = 0; i < 2 * wlen; i += 2) {
        newword = (newword << 2) + (((w >> i) & 3) + 2) % 4;
    }
    return newword;
}

// Re-enable other version
template <typename T>
uint64_t mathash(const std::vector<T>& A) {
    if (A.size() < size_t(dim2)) throw std::out_of_range("mathash: vector too small");
    uint64_t result = 0xcbf29ce484222325ULL ^ uint64_t(A[0]);
    for (int i = 1; i < dim2; ++i) result ^= ((result * 1099511628211ULL) + uint64_t(A[i]));
    return result;
}


/*              */


// Returns a hash of a matrix https://en.wikipedia.org/wiki/Fowler%E2%80%93Noll%E2%80%93Vo_hash_function#FNV_hash_parameters
/*
template <typename T>
uint64_t mathash(std::vector<T>& A) {
    //uint128 result = 0x6c62272e07bb014262b821756295c58d + A[0];
    uint64_t result = 0xcbf29ce484222325 + A[0];
    for (int i = 1; i < dim2; ++i) {
        result ^= ((result * result) << 1) + A[i];
    }
    return result;
}
*/

// Compares the upper 64 bits of two uint128s
bool high64comp(unsigned __int128 a, unsigned __int128 b) {
    return (uint64_t((a >> 64)&0xFFFFFFFFFFFFFFFF) < uint64_t((b >> 64)&0xFFFFFFFFFFFFFFFF));
}

/* Matrix ops */ 

// Set input matrix to be the identity matrix in-place
template <typename T>
void setidentity(std::vector<T>& I) {
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            I[i*dim+j] = T(i == j);
        }
    }
}

// Modular matrix addition, store the result in C
template <typename T>
void matadd(std::vector<T>& A, std::vector<T>& B, std::vector<T>& C) {
    for (int i = 0; i < dim2; i++) {
        C[i] = T((uint128(A[i]) + uint128(B[i])) % uint128(mod));
    }
}

// Modular matrix substraction, store the result in C
template <typename T>
void matsub(std::vector<T>& A, std::vector<T>& B, std::vector<T>& C) {
    for (int i = 0; i < dim2; i++) {
        C[i] = T((uint128(mod) + uint128(A[i]) - uint128(B[i])) % uint128(mod));
    }
}

// Modular matrix multiplication, store the result in C
// Contains implicit casts to uint128
/*
template <typename T>
void matmul(std::vector<T>& A, std::vector<T>& B, std::vector<T>& C) {
    for (int i = 0; i < dim; i++) {
        for (int j=0;j<dim;j++) {
            uint128 temp = 0;
            for (int k = 0; k < dim; k++) {
                temp += uint128(A[i * dim + k]) * uint128(B[k * dim + j]);
            }
            C[i * dim + j] = T(temp % uint128(mod)); // changed mod to uint128(mod) for testing
        }
    }
}
*/



/* Arithmetic */ 

// Integer version of pow
template <typename T>
T ipow(T base, T exponent) {
    T result = 1;
    for (T i=0;i<exponent;i++) {
        result*=base;
    }
    return result;
}


/* Word operations */ 

// Return std::string version of a word in unsigned __int128 form
std::string strword(const uint64_t w, const int length) {
    std::string word = "";
    const std::array<char,4> lets = {'X', 'Y', 'x', 'y'};
    for (int i = 2*(length - 1); i >= 0; i-=2) {
        word += lets[(w >> i) & 3];
    }
    return word;
}

uint64_t intword(const std::string &startword) {
    uint64_t retint = 0;
    for (auto &c : startword) {
        switch (c) {
            case 'X':
                retint = (retint << 2) + 0;
                break;
            case 'Y':
                retint = (retint << 2) + 1;
                break;
            case 'x':
                retint = (retint << 2) + 2;
                break;
            case 'y':
                retint = (retint << 2) + 3;
                break;
            default:
                break;
        }
    }
    return retint;
}

// Used to initialize an oldwords std::array passed into leftwords
void setwords(std::array<uint64_t,16>& words) {
    for (int i = 0; i < 16; i++) {
        words[i] = 0;
    }
}

// Return a version of the word that is reversed with inverted letters
/*
uint64_t invertword(uint64_t w, int wlen) {
    uint64_t newword = 0;
    for (int i = 0; i < 2 * wlen; i += 2) {
        newword = (newword << 2) + (((w >> i) & 3) + 2) % 4;
    }
    return newword;
}
*/

// Reads in an int word, and counts the number of letters of each type.
std::array<int,4> getcounts(uint64_t sw, int length) {
    std::array<int,4> counts;
    for (int i=0;i<4;i++) counts[i] = 0;
    for (int l=2*(length-1); l>=0; l-=2) {
        counts[(sw>>l)&3]++;
    }
    return counts;
}

/* Inversion */ 

int invnum(const uint64_t& w, const int& wlen) {
    int v = 0;
    for (int j=2*(wlen-1);j>=0;j-=2) {
        if ( (((w>>j) & 3 ) != 3) && (((w>>j) & 3) != 1) ) continue;
        for (int k=j-2; k >= 0; k-=2) {
            if ( (((w>>k) & 3) != 2) && (((w>>k) & 3) != 0) ) continue;
                v += ((( (w >> j) & 3 ) == 1) ? 1 : -1) * ((( (w >> k) & 3) == 0) ? 1 : -1);
        }
    }
    return v;
}

int minabcd(int remlen, int xtarg2, int ytarg2) {
   if (xtarg2>0 || ytarg2<0) throw std::invalid_argument("x or y degree 2 target out of range.");
   if (remlen+3*xtarg2+ytarg2<0) return xtarg2*(remlen+xtarg2+ytarg2) >> 1; // y^b X^c Y^d
   if ((remlen-xtarg2-3*ytarg2)<0) return -ytarg2*(remlen-xtarg2-ytarg2) >> 1; // x^a y^b X^c
   return -(ipow((remlen-xtarg2+ytarg2),2) >> 4); // parabola min in interval a,d >= 0
}

std::tuple<int, int> minmaxinv(int remlen, int xtarg2, int ytarg2) {
    int m;
    if ((abs(xtarg2)+abs(ytarg2)>remlen) || (remlen+xtarg2+ytarg2)%2==1)
        throw std::invalid_argument("x or y degree out of range");
    if (xtarg2<=0) {
        if (ytarg2>=0) m = minabcd(remlen,xtarg2,ytarg2);
        else m = xtarg2*ytarg2+minabcd(remlen,ytarg2,-xtarg2);
    } else {
        if (ytarg2<=0) m = minabcd(remlen,-xtarg2,-ytarg2);
        else m = xtarg2*ytarg2+minabcd(remlen,-ytarg2,xtarg2);
    }
    return std::tuple<int, int>{m, xtarg2*ytarg2-m};
}

template <typename T>
std::string strmat(std::vector<T>& a) {
    std::string word = "[[";
    for (int i = 0; i < dim2; i++) {
        if (i % dim == 0 && i != 0) {
            word += "],[";
        } else {
            if (i != 0) {word += ",";}
        }
        word += std::to_string(a[i]);
    }
    word += "]]";
    return word;
}

/*
 * Legacy/unused.
 
 
 template<typename T> // gcc 9.4 breaks make_shared, which is the gcc version of the HPC.
 shared_ptr<T> make_shared_std::array(size_t size) {
    static_assert(is_std::array_v<T>, "T must be an std::array type");
    using ElementType = typename remove_extent<T>::type;
    return shared_ptr<T>(new ElementType[size]);
 }

// Return std::string version of a matrix of uint64_ts

int invnum(std::string s) {
    int t=0;
    for (int j=0; j < int(s.length()-1); j++) {
        if (s[j]!='y' && s[j]!='Y') continue;
        for (int k=j+1;k<int(s.length());k++) {
            if (s[k]!='x' && s[k]!='X') continue;
            int jval = (s[j]=='Y') ? 1:-1; // differs from the py code because
            int kval = (s[k]=='X') ? 1:-1; // canwords uses x = X^{-1} convention
            t+=jval*kval;
        }
    }
    return t;
}

 */

#endif
