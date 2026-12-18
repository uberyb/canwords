/*  SMALLWORDS
 *  Daniel Tobias, U.C. Davis, 2024.
 *
 *  A smaller routine to be paired with canwords to recover the left half of a
 *  self-cancelling word.
 *
 *  W := group element, w := its inverse
 *  canwords finds the right half of a SCW w_r such that: W_l = w_r, i.e. 
 *      W_l = w_r mod p^k.
 *  We split W_l = W_ll W_lr so that
 *      W_ll W_lr = w_r mod p^k  ===>  W_ll = w_r w_lr mod p^k.
 *  W_ll can start with the letters yY but that's it, since W_r will end with x.
 *  We don't need degree 1 and 2 segregation since that's a parallelization trick, and the right words are already pruned by lexical ordering and cyclicality.
 */

#pragma once
const char* version = "1.0.1";

#include <algorithm>
#include <bits/stdc++.h>
#include <random>
#include <stdint.h>
#include <string>
#include <vector>
#include <getopt.h>
#include <chrono>
#include <unistd.h>
#include <tuple>
#include <stdexcept>
#include <thread>
#include <sched.h>
#include <mutex>
//#include <boost/unordered/unordered_flat_set.hpp>

//#include "wordarith.h"


using namespace std;
using uint64 = uint64_t;
using uint8 = uint8_t;
__extension__ using uint128 = unsigned __int128;

int dim=2;
int dim2=4;
uint64 prime=101;
uint64 exponent=1;
uint64 mod;
int leftdepth=16;
int middepth=16;
int rightdepth=16;
const int minint=(-1)*0x8888888;

mutex hashmtx;
mt19937_64 randgen;


struct High64Hash {
    size_t operator()(uint128 x) const {
        return static_cast<size_t>(x >> 64);
    }
};

struct High64Equal {
    bool operator()(uint128 a, uint128 b) const {
        return uint64(a>>64)==uint64(b>>64);
    }
};

//boost::unordered_flat_set<uint128, High64Hash, High64Equal> hashtable;
vector<uint128> hashtable;
//boost::unordered_flat_set<uint64> hashtable;

array<vector<uint64>, 4> mats;
const uint64 mask64 = 0xFFFFFFFFFFFFFFFF;
const array<char,4> lets = {'X', 'Y', 'x', 'y'};


// D_4 x D_2 translations
const uint128 translatetable[4][8] =    {{0, 1, 2, 3, 0, 2, 1, 3},
                                         {1, 2, 3, 0, 3, 1, 0, 2},
                                         {2, 3, 0, 1, 2, 0, 3, 1},
                                         {3, 0, 1, 2, 1, 3, 2, 0}};



char swapChar(char c) {
    if (c >= 'A' && c <= 'Z')
        return c + ('a' - 'A'); // convert to lowercase
    else if (c >= 'a' && c <= 'z')
        return c - ('a' - 'A'); // convert to uppercase
    return c;
}

void invertstring(string& s) {
    reverse(s.begin(),s.end());
    transform(s.begin(),s.end(),s.begin(),swapChar);
}

// Return string version of a matrix of uint64s
template <typename T>
string strmat(vector<T>& a) {
    string word = "[[";
    for (int i = 0; i < dim2; i++) {
        if (i % dim == 0 && i != 0) {
            word += "],[";
        } else {
            if (i != 0) {word += ",";}
        }
        word += to_string(a[i]);
    }
    word += "]]";
    return word;
}

// Used to initialize an oldwords array passed into leftwords
void setwords(array<uint64,16>& words) {
    for (int i = 0; i < 16; i++) {
        words[i] = 0;
    }
}

// Compares the upper 64 bits of two uint128s
bool high64comp(uint128 a, uint128 b) {
    return (uint64((a >> 64)&mask64) < uint64((b >> 64)&mask64));
}

// Returns a hash of a matrix https://en.wikipedia.org/wiki/Fowler%E2%80%93Noll%E2%80%93Vo_hash_function#FNV_hash_parameters
template <typename T>
uint64 mathash(vector<T>& A) {
    uint64 result = 0xcbf29ce484222325 + A[0];
    for (int i = 1; i < dim2; ++i) {
        result ^= ((result * result) << 1) + A[i];
    }
    return result;
}

// Set input matrix to be the identity matrix in-place
template <typename T>
void setidentity(vector<T>& I) {
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            I[i*dim+j] = uint64(i == j);
        }
    }
}

// Modular matrix addition, store the result in C
template <typename T>
void matadd(vector<T>& A, vector<T>& B, vector<T>& C) {
    for (int i = 0; i < dim2; i++) {
        C[i] = T((uint128(A[i]) + uint128(B[i])) % uint128(mod));
    }
}

// Modular matrix substraction, store the result in C
template <typename T>
void matsub(vector<T>& A, vector<T>& B, vector<T>& C) {
    for (int i = 0; i < dim2; i++) {
        C[i] = T((uint128(mod) + uint128(A[i]) - uint128(B[i])) % uint128(mod));
    }
}

// Modular matrix multiplication, store the result in C
// Contains implicit casts to uint128
template <typename T>
void matmul(const vector<T>& A, const vector<T>& B, vector<T>& C) {
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            uint128 temp = 0;
            for (int k = 0; k < dim; k++) {
                temp += uint128(A[i * dim + k]) * uint128(B[k * dim + j]);
            }
            C[i * dim + j] = T(temp % uint128(mod)); // changed mod to uint128(mod) for testing
        }
    }
}

// Modify two matrices in-place which are inverses of each other.
template <typename T>
void makepair(vector<T>& M, vector<T>& m) {
    uniform_int_distribution<uint64> dist(1, mod); // Setting the type to uint128 breaks things
    vector<T> A(dim2);
    vector<T> temp(dim2);
    for (int i = 0; i < dim2; i++) {
        A[i] = uint64(uint128(prime) * uint128(dist(randgen)) % uint128(mod));
    }
    setidentity(temp);
    matsub(temp, A, M);
    setidentity(m);
    for (uint64 i = 1; i < exponent; i++) {
        matmul(m, A, temp);
        setidentity(m);
        matadd(temp, m, m);
    }
    // Verify M*m = I
    {
        vector<T> check(dim2);
        matmul(M, m, check);
        for (int i = 0; i < dim2; i++) {
            if (check[i] != T(i % (dim+1) == 0)) {
                cerr << "ERROR: makepair produced non-inverse matrices" << endl;
                exit(1);
            }
        }
    }
}
template <typename T>
T ipow(T base, T exponent) {
    T result = 1;
    for (T i=0;i<exponent;i++) {
        result*=base;
    }
    return result;
}
uint128 intword(const std::string &startword) {
    uint128 retint = 0;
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

// Return std::string version of a word in unsigned __int128 form
std::string strword(const uint128 w, const int length) {
    std::string word = "";
    const std::array<char,4> lets = {'X', 'Y', 'x', 'y'};
    for (int i = 2*(length - 1); i >= 0; i-=2) {
        word += lets[(w >> i) & 3];
    }
    return word;
}

uint128 invertword(uint128 w, int wlen) {
    uint128 newword = 0;
    for (int i = 0; i < 2 * wlen; i += 2) {
        newword = (newword << 2) + (((w >> i) & 3) + 2) % 4;
    }
    return newword;
}

void rightwords( uint128 word, int length, const int letter, const int targdepth, vector<uint64>& oldmat, const vector<uint64>& premat, const string& preword )
{
    word = (word << 2) + letter;
    length++;
    vector<uint64> newmat(dim2);

    matmul(oldmat, mats[letter], newmat);
    if (length == targdepth) {
        vector<uint64> finalmat(dim2);
        setidentity(finalmat);
        matmul(premat,newmat,finalmat);
        uint128 hashval = (uint128(mathash(finalmat)) << 64);
        //auto search = lower_bound(hashtable.begin(),hashtable.end(),hashval,high64comp);
        auto lo = lower_bound(hashtable.begin(), hashtable.end(), hashval, high64comp);
        auto hi = upper_bound(hashtable.begin(), hashtable.end(), hashval, high64comp);
        /*
        if ( search != hashtable.end() && ((*search)>>64) == (hashval>>64) ) {
            cerr<<"Landed in search."<<endl;
            cout<<strword((*search)&mask64,middepth)<<strword(invertword(word,targdepth),targdepth)<<preword<<endl;
        }
        */
        string WR = preword;
        invertstring(WR);
        for (auto it = lo; it != hi; ++it) {
            cout << strword((*it) & mask64, middepth)
            << strword(invertword(word, targdepth), targdepth)
            << WR
            << "\n";
        }
    } else {
        for (int i = 3; i < 6; i++) {
            rightwords( word,length,(letter+i)%4,targdepth,newmat,premat,preword );
        }
    }
}

// correspond to the W_lr in my note. This is cached and doesn't use preword (why is it passed?)
void leftwords(uint128 word, int length, const int letter, vector<uint64>& oldmat, const string& preword)
{
    word = (word << 2) + letter;
    length++;
    vector<uint64> newmat(dim2);
    matmul(oldmat, mats[letter], newmat);
    if (length == middepth) {
        uint128 hashval = (uint128(mathash(newmat))<<64)+uint128(word&mask64);
        hashtable.emplace_back(hashval);
        //if ( auto search = hashtable.find(hashval);search!=hashtable.end() ) {
        //}
    } else {
        for (int i = 3; i < 6; i++) {
            leftwords( word,length,(letter+i)%4,newmat,preword );
        }
    }
}

vector<uint64> wordtomat(uint128 sw, int length) { // The correct setwords routine. It should replace it. It's needed in the parallel process
    vector<uint64> mat(dim2);
    setidentity(mat);
    vector<uint64> I(dim2);
    setidentity(I);
    vector<uint64> oldmat(dim2);
    setidentity(oldmat);

    for (int l=2*(length-1);l>=0;l-=2) {
        int letter = (sw >> l)&3;
        matmul(oldmat, mats[letter], mat);
        matmul(mat,I,oldmat);
    }
    return mat;
}


int main(int argc, char* argv[]) {
    uint64 seed = 1;//time(NULL);               // random seed used for matrix initialization.
    string preword;

    const char* const short_opts = "w:p:d:e:l:m:r:s:";
    const option long_opts[] = {
        {"preword", required_argument, nullptr, 'w'},
        {"prime", required_argument, nullptr, 'p'},
        {"dim",required_argument, nullptr, 'd'},
        {"exp", required_argument, nullptr, 'e'},
        {"leftdepth", required_argument, nullptr, 'l'},
        {"middepth", required_argument, nullptr, 'm'},
        {"rightdepth", required_argument, nullptr, 'r'},
        {"seed", required_argument, nullptr, 's'},
        {nullptr, 0, nullptr, 0}
    };
    while(true) {
        const auto opt = getopt_long(argc, argv, short_opts, long_opts, nullptr);
        if (-1 == opt) break;
        switch(opt) {
                    case 'p':
                        prime = stoull(optarg);
                        break;
                    case 'd':
                        dim = stoi(optarg);
                        break;
                    case 'e':
                        exponent = stoull(optarg);
                        break;
                    case 'l':
                        leftdepth = stoi(optarg);
                        break;
                    case 'r':
                        rightdepth = stoi(optarg);
                        break;
                    case 'm':
                        middepth = stoi(optarg);
                        break;
                    case 's':
                        seed = stoi(optarg);
                        break;
                    case 'w':
                        preword = optarg;
                        break;
                    default:
                        break;
                }
    }

    mod = uint64(ipow(prime, exponent));
    dim2 = dim*dim;
    randgen.seed(seed);
    
    vector<uint64> X(dim2);
    vector<uint64> x(dim2);
    makepair(X, x);

    vector<uint64> Y(dim2);
    vector<uint64> y(dim2);
    makepair(Y, y);

    vector<uint64> I(dim2);
    setidentity(I);

    mats[0] = X;
    mats[1] = Y;
    mats[2] = x;
    mats[3] = y;

    cerr << "leftdepth " << leftdepth << " middepth " << middepth << " rightdepth " << rightdepth << endl;
    uint128 ipreword = intword(preword);
    cerr<<"ipreword is "<<strword(ipreword,(int)preword.size())<<endl;
    vector<uint64> premat = wordtomat(ipreword,(int)preword.size());
    cerr<<"premat is "<<strmat(premat)<<endl;

    setidentity(I);
    leftwords(0,0,0,I,preword);
    setidentity(I);
    leftwords(0,0,1,I,preword);
    setidentity(I);
    leftwords(0,0,2,I,preword);
    setidentity(I);
    leftwords(0,0,3,I,preword);
    cerr << "hashtable size "<<hashtable.size()<<endl;
    if ( hashtable.size() == 0 ) return 0;
    sort(hashtable.begin(),hashtable.end(),high64comp);

    //invertstring(preword);
    setidentity(I);
    rightwords(0,0,0,leftdepth,I,premat,preword);
    setidentity(I);
    rightwords(0,0,1,leftdepth,I,premat,preword);
    setidentity(I);
    rightwords(0,0,2,leftdepth,I,premat,preword);
    setidentity(I);
    rightwords(0,0,3,leftdepth,I,premat,preword);

    exit(0);
}
