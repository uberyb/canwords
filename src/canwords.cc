/*
 *
 * CANWORDS
 * Daniel Tobias, U.C. Davis, 2024.
 *
 */

#pragma once
const char* version="1.0.7";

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
#include <sched.h>
#include <mutex>
#include <iostream>

#include "wordarith.h" // helper functions

using namespace std;
using uint64 = uint64_t;
using uint8 = uint8_t;
__extension__ using uint128 = unsigned __int128;

const int MININT =(-1)*0x8888888;
const uint64 mask64 = 0xFFFFFFFFFFFFFFFF;

mutex hashmtx;
mt19937_64 randgen;

vector<shared_ptr<vector<uint64>>> minitables;
vector<uint64> hashtable;
array<vector<uint64>, 4> mats;

// D_4 x D_2 translations
const uint64 translatetable[4][8] =    {{0, 1, 2, 3, 0, 2, 1, 3},
                                         {1, 2, 3, 0, 3, 1, 0, 2},
                                         {2, 3, 0, 1, 2, 0, 3, 1},
                                         {3, 0, 1, 2, 1, 3, 2, 0}};


// Modify two matrices in-place which are inverses of each other.
template <typename T>
void makepair(std::vector<T>& M, std::vector<T>& m) {
    std::uniform_int_distribution<T> dist(1, mod); // Setting the type to uint128 breaks things
    std::vector<T> A(dim2);
    std::vector<T> temp(dim2);
    for (int i = 0; i < dim2; i++) {
        A[i] = T(uint64_t(uint128(prime) * uint128(dist(randgen)) % uint128(mod)));
    }
    setidentity(temp);
    matsub(temp, A, M);
    setidentity(m);
    for (unsigned int i=1;i<exponent;i++) {
        matmul(m, A, temp);
        setidentity(m);
        matadd(temp, m, m);
    }
    // Verify M*m = I
    {
        std::vector<T> check(dim2);
        matmul(M, m, check);
        for (int i = 0; i < dim2; i++) {
            if (check[i] != T(i % (dim+1) == 0)) {
                cerr << "ERROR: makepair produced non-inverse matrices" << endl;
                exit(1);
            }
        }
    }
}

// Populates a hash table with hash of matrix product of a word in X,x,Y,y (in upper 64 bits) and the word (in the lower 64 bits)
void rightwords( uint64 word, int length, const int letter, vector<uint64>& oldmat,
                int xcount, int ycount, int xinvcount, int yinvcount,
                const int targ_X, const int targ_Y, const int targ_V, array<uint64,16> oldwords,
                const int ft, const int rt)
{
    word = (word << 2) + translatetable[letter][0];
    length++;
    if (targ_X > MININT && targ_Y > MININT) { // degree 1 check
        switch(letter){
            case 0:
                xcount++;
                break;
            case 1:
                ycount++;
                break;
            case 2:
                xinvcount++;
                break;
            case 3:
                yinvcount++;
                break;
            default:
                break;
            }
        if (abs(xcount-xinvcount-targ_X) + abs(ycount-yinvcount-targ_Y) > (rightdepth-length)) {
            return;
        }
    }

    if (targ_V > MININT) {
       if ((rightdepth-length-abs(targ_X-(xcount-xinvcount))-abs(targ_Y-(ycount-yinvcount))) % 2 != 0) {
           return; // parity check
       }
       int v1 = invnum(word,length);
       tuple<int,int> v2 = minmaxinv(rightdepth-length,targ_X-(xcount-xinvcount),targ_Y-(ycount-yinvcount));
       int v3 = (ycount-yinvcount)*(targ_X-(xcount-xinvcount));
       if ((get<0>(v2)>targ_V-v1-v3) || ((targ_V-v1-v3)>get<1>(v2))) {
           return;
       }
    }

    vector<uint64> newmat(dim2);
    array<uint64,16> newwords;
    uint64 sword = word;
    uint64 mask = uint64((uint128(1) << (2 * uint64(length))) - 1);


    if (length <= ft) {
        for (int i=0;i<8;i++) newwords[i] = (oldwords[i] << 2) + translatetable[letter][i];
        // Also check if shifts of the word are lexically first
        for (int j=0;j<length-1;j++) {
            for (int k=0;k<8;k++) if (sword > (newwords[k] & mask)) {
                    return;
            }
            mask >>= 2;
            sword >>= 2;
        }
    }

    if (length <= rt) {
        for (int i=0;i<8;i++) newwords[i+8] = oldwords[i+8] + (translatetable[letter][i] << (2*length));
        // Just check if any of the reversals are lexically first
        for (int i=8;i<16;i++) if (word > newwords[i]) {

            return;
        }
    }

    matmul(oldmat,mats[letter],newmat);
    if (length == rightdepth) {
        auto hval = mathash(newmat);
        auto lb = lower_bound(hashtable.begin(),hashtable.end(),hval);

        if (lb != hashtable.end() && *lb == hval)
            // need a smaller MITM search here, but can be post processed.
            cout<<strword(word,length)<<endl;

    } else {
        for (int i = 3; i < 6; i++) {
            rightwords( word,length,(letter+i)%4,newmat,xcount,ycount,xinvcount,yinvcount,targ_X,targ_Y,targ_V,newwords,ft,rt );
        }
    }
}

// Finds collisions between matrix product of a word in X,x,Y,y and upper 64 bits of items in the hash table. Collisions are pushed to "solutions" vect
void leftwords(uint64 word, int length, const int letter, vector<uint64>& oldmat,
               int xcount, int ycount, int xinvcount, int yinvcount,
               const int targ_X, const int targ_Y, const int targ_V, shared_ptr<vector<uint64>> minihash)
{
    word = (word << 2) + letter;
    length++;
    if (targ_X > MININT && targ_Y > MININT) {
        switch(letter){
            case 0:
                xcount++;
                break;
            case 1:
                ycount++;
                break;
            case 2:
                xinvcount++;
                break;
            case 3:
                yinvcount++;
                break;
            default:
                break;
            }
        if (abs(xcount-xinvcount-targ_X) + abs(ycount-yinvcount-targ_Y) > (leftdepth-length)) { // check if target #X-#x and #Y-#y is reachable
            return;
        }
    }

    if (targ_V > MININT) {
        if ((leftdepth-length-abs(targ_X-(xcount-xinvcount))-abs(targ_Y-(ycount-yinvcount))) % 2 != 0) {
           return; // parity check
        }
       int v1 = invnum(word,length);
       tuple<int,int> v2 = minmaxinv(leftdepth-length,targ_X-(xcount-xinvcount),targ_Y-(ycount-yinvcount));

       int v3 = (ycount-yinvcount)*(targ_X-(xcount-xinvcount));
       if ((get<0>(v2)>(targ_V-v1-v3)) || ((targ_V-v1-v3)>get<1>(v2))) { // segregation on signed inversion number
           return;
        }
    }
    vector<uint64> newmat(dim2);
    matmul(oldmat, mats[letter], newmat);
    if (length == leftdepth) {
        minihash->push_back(mathash(newmat));
    } else {
        for (int i = 3; i < 6; i++) {
            leftwords( word,length,(letter+i)%4,newmat,xcount,ycount,xinvcount,yinvcount,targ_X,targ_Y,targ_V,minihash );
        }
    }
}

vector<uint64> wordtomat(uint64 sw, int length) { // The correct setwords routine. It should replace it. It's needed in the parallel process
    vector<uint64> mat(dim2);
    setidentity(mat);
    vector<uint64> I(dim2);
    setidentity(I);
    vector<uint64> oldmat(dim2);
    setidentity(oldmat);

    for (int l = 2*(length-1); l >= 0; l-=2) {
        int letter = (sw >> l)&3;
        matmul(oldmat, mats[letter], mat);
        matmul(mat,I,oldmat);
    }
    return oldmat;
}

#ifdef MULTITHREADING_ENABLED
#include <math.h>
#include <thread>

vector<uint64> prefix_table;                   // populates a list of prefix words to ferry off to each thread.
vector<array<uint64,16>> word_symmetry_table;

//a smaller implementation of leftwords is needed to generate all valid words up to a certain length.
void fill_prefixes(uint64 word, int length,
               int xcount, int ycount, int xinvcount, int yinvcount,
               const int letter, const int targdepth, const int prunedepth,
               const int targ_X, const int targ_Y, const int targ_V, array<uint64,16> oldwords, const bool use_word_arrays)
{
    word = (word << 2) + letter;
    length++;
    if (targ_X > MININT && targ_Y > MININT) {
        switch(letter){
            case 0:
                xcount++;
                break;
            case 1:
                ycount++;
                break;
            case 2:
                xinvcount++;
                break;
            case 3:
                yinvcount++;
                break;
            default:
                break;
            }
        if (abs(xcount-xinvcount-targ_X) + abs(ycount-yinvcount-targ_Y) > (prunedepth-length)) {
            return;
        }
    }
    if (targ_V > MININT && prunedepth > length+1) {
       if ((prunedepth-length-abs(targ_X-(xcount-xinvcount))-abs(targ_Y-(ycount-yinvcount))) % 2 != 0) {
           return; // parity check
        }
       int v1 = invnum(word, length);
       tuple<int,int> v2 = minmaxinv(prunedepth-length,targ_X-(xcount-xinvcount),targ_Y-(ycount-yinvcount));
       int v3 = (ycount-yinvcount)*(targ_X-(xcount-xinvcount));
       if ((get<0>(v2)>targ_V-v1-v3) || ((targ_V-v1-v3)>get<1>(v2))) {
           return;
       }
    }

    array<uint64,16> newwords;
    if ( use_word_arrays ) {
        for (int i = 0; i < 8; i++) newwords[i] = (oldwords[i] << 2) + translatetable[letter][i];
        for (int i = 0; i < 8; i++) newwords[i+8] = oldwords[i+8] + (translatetable[letter][i] << (2*length));
    }

    if (length == targdepth) {
        lock_guard<mutex> lock(hashmtx);
        prefix_table.push_back(word);
        // word_entry re-applies the final prefix letter inside rightwords, so the
        // stored arrays must lag one letter behind the stored word.
        word_symmetry_table.push_back(oldwords);
    } else {
        for (int i = 3; i < 6; i++) {
            fill_prefixes( word,length,xcount,ycount,xinvcount,yinvcount,(letter+i)%4,targdepth,prunedepth,targ_X,targ_Y,targ_V,newwords,use_word_arrays );
        }
    }
}

// entry function to call into rightwords or leftwords.
void word_entry(const int index, const int search_type, uint64 word, int length, const int letter,
        const int targ_X, const int targ_Y, const int targ_V, const int ft, const int rt) {

    auto counts = getcounts(word,length);
    auto pfix_mat = wordtomat(word,length);
    auto minihash = make_shared<vector<uint64>>(); //
    switch (search_type) {
        case 0:
            leftwords(word,length,letter,pfix_mat,counts[0],counts[1],counts[2],counts[3],targ_X,targ_Y,targ_V,minihash);
            sort(minihash->begin(),minihash->end());
            {
                lock_guard<mutex> lock(hashmtx);
                minitables.push_back(move(minihash)); // hand off the pointer to the mini hash table before destruction
            }
            break;
        case 1:
            {
                auto oldwords = word_symmetry_table[index];
                rightwords(word,length,letter,pfix_mat,counts[0],counts[1],counts[2],counts[3],targ_X,targ_Y,targ_V,oldwords,ft,rt);
            }
            break;
        default:
            break;
    }
}
#endif

int main(int argc, char* argv[]) {
    uint64 seed = time(NULL);               // random seed used for matrix initialization.
    int fw_prune = 0;                       // these are the depths for which we do forward and reverse
    int bw_prune = 0;                       // dihedral pruning.
    int targ_X=MININT; int targ_Y=MININT;   // degree 1 segregation variables
    int targ_V=MININT;                      // degree 2 segregation variable
    size_t hash_table_size=0;                  // maximum size needed for the hash table, used for efficient memory reservation.
    unsigned int nthreads=0;
    unsigned int nlets=0;
    char left_start=0;                      // 0=both, 'Y'=Y-starting only, 'y'=y-starting only

    const char* const short_opts = "p:d:e:l:r:h:s:f:b:";
    const option long_opts[] = {
        {"prime", required_argument, nullptr, 'p'},
        {"dim",required_argument, nullptr, 'd'},
        {"exp", required_argument, nullptr, 'e'},
        {"leftdepth", required_argument, nullptr, 'l'},
        {"rightdepth", required_argument, nullptr, 'r'},
        {"hash_table_size", required_argument, nullptr, 'h'},
        {"seed", required_argument, nullptr, 's'},
        {"fw-prune", required_argument, nullptr, 'f'},
        {"bw-prune", required_argument, nullptr, 'b'},
        {"targ-x", required_argument, nullptr, 1000},
        {"targ-y", required_argument, nullptr, 1001},
        {"targ-v", required_argument, nullptr, 1002},
        {"threads", required_argument, nullptr, 1003},
        {"prefix-len", required_argument, nullptr, 1004},
        {"left-start", required_argument, nullptr, 1005},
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
                    case 's':
                        seed = stoi(optarg);
                        break;
                    case 'f':
                        fw_prune = stoi(optarg);
                        break;
                    case 'b':
                        bw_prune = stoi(optarg);
                        break;
                    case 'h':
                        hash_table_size=stoull(optarg);
                        break;
                    case 1000:
                        targ_X=stoi(optarg);
                        break;
                    case 1001:
                        targ_Y=stoi(optarg);
                        break;
                    case 1002:
                        targ_V=stoi(optarg);
                        break;
                    case 1003:
                        nthreads=stoi(optarg);
                        break;
                    case 1004:
                        nlets=stoi(optarg);
                        break;
                    case 1005:
                        left_start=optarg[0];
                        break;
                    default:
                        break;
                }
    }

    cerr<<"canwords v"<<version<<endl<<"seed "<<seed<<endl
    <<"targ_X "<<targ_X<<endl<<"targ_Y "<<targ_Y<<endl<<"targ_V "<<targ_V<<endl
        <<"hash_table_requested "<<hash_table_size<<endl
        <<"fw_prune "<<fw_prune<<endl
        <<"bw_prune "<<bw_prune<<endl
        <<"length "<<leftdepth+rightdepth<<endl
        <<"leftlen "<<leftdepth<<endl
        <<"left_start "<<(left_start ? string(1,left_start) : "both")<<endl
        <<"nlets "<<nlets<<endl
        <<"nthreads "<<nthreads<<endl
        #ifdef MULTITHREADING_ENABLED
	<<"MULTI_ENABLED"<<endl;
        #endif
        ;

    mod = uint64(ipow(prime, exponent));
    dim2 = dim*dim;
    randgen.seed(seed);

    vector<uint64> X(dim2);
    vector<uint64> x(dim2);
    makepair(X,x);

    vector<uint64> Y(dim2);
    vector<uint64> y(dim2);
    makepair(Y,y);

    vector<uint64> I(dim2);
    setidentity(I);
    mats[0] = X;
    mats[1] = Y;
    mats[2] = x;
    mats[3] = y;

    array<uint64,16> oldwords = {};
    //setwords(oldwords);

    if (hash_table_size > 0) hashtable.reserve(hash_table_size);
    #ifdef MULTITHREADING_ENABLED
    if ( nthreads > thread::hardware_concurrency() ) throw runtime_error("number of thread requested exceeds hardware");
    //int nlets = static_cast<int>(log(nthreads/2.0)/log(3.0)) + 1; // should have 3^(nlets-1) = # threads since there's a fixed prefix now.
    // Filling prefixes
    {
        if (left_start == 0 || left_start == 'Y')
            fill_prefixes(0,0,0,0,0,0,1,nlets,leftdepth,targ_X,targ_Y,targ_V,ref(oldwords),false);
        if (left_start == 0 || left_start == 'y')
            fill_prefixes(0,0,0,0,0,0,3,nlets,leftdepth,targ_X,targ_Y,targ_V,ref(oldwords),false);
    }

    // determine which cpu ids are available and record them in `cpus`
    vector<int> cpus;
    {
        cpu_set_t available_cpuset;
        if (sched_getaffinity(0,sizeof(cpu_set_t),&available_cpuset) == -1) {
            cerr<<"error getting available CPUs: "<<strerror(errno)<<endl;
        } else {
            for (int i = 0; i < CPU_SETSIZE; i++) {
                if (CPU_ISSET(i, &available_cpuset)) {
                    cpus.push_back(i);
                }
            }
        }
    }

    counting_semaphore<> sem(nthreads);

    // Multi-threaded leftwords. Each routine gets a prefix.
    auto start = chrono::high_resolution_clock::now();
    auto duration = chrono::duration_cast<chrono::seconds>(chrono::high_resolution_clock::now()-start);
    {
        vector<thread> threads;
        threads.reserve(nthreads);
        int cpu_ind = 0;
        for (auto word : prefix_table) {
            sem.acquire(); // block until a core is available.
            int assigned_cpu = cpus[cpu_ind % nthreads];
            threads.emplace_back([=, &sem]() {
                // Set affinity inside the thread to avoid race where thread exits before setting affinity
                cpu_set_t cpuset;
                CPU_ZERO(&cpuset);
                CPU_SET(assigned_cpu, &cpuset);
                int rc = pthread_setaffinity_np(pthread_self(), sizeof(cpu_set_t), &cpuset);
                if (rc != 0) {
                    cerr << "failed to set thread affinity for assigned cpu " << assigned_cpu
                            << " error num " << rc << endl;

                    cerr << "debug:" << endl << "\tavailable cpus ";
                    for (auto cpu: cpus) {
                        cerr << to_string(cpu) << " ";
                    }
                    cerr << endl;
                    cerr << "\tassigned cpu: " << assigned_cpu << endl;
                    cerr << "\tcpu_ind: " << cpu_ind << endl;
                    throw runtime_error("failed to set thread affinity");
                }
                word_entry(0,0,word>>2,nlets-1,word&3,targ_X,targ_Y,targ_V,fw_prune,bw_prune);
                sem.release(); // signal to release the thread once task is complete.
            });
            cpu_ind++;
        }
    for (auto& th : threads) {
            if (th.joinable()) th.join();
        }
        duration = chrono::duration_cast<chrono::seconds>(chrono::high_resolution_clock::now()-start);
        cerr<<"leftwords_time "<<duration.count()<<endl;
    }
    start = chrono::high_resolution_clock::now();
    for (auto miniptr: minitables){
        hashtable.insert(hashtable.end(),make_move_iterator(miniptr->begin()),make_move_iterator(miniptr->end()));
    }
    minitables.clear();
    duration = chrono::duration_cast<chrono::seconds>(chrono::high_resolution_clock::now()-start);
    cerr<<"minitables_merge "<<duration.count()<<endl;
    if (hashtable.size() == 0) { cerr<< " empty hash table. exiting.\n"; exit(0); }
    cerr<<"hashtable_size "<<hashtable.size()<<endl;
    start = chrono::high_resolution_clock::now();
    sort(hashtable.begin(),hashtable.end()); // consider replacing with a parallel sort.
    duration = chrono::duration_cast<chrono::seconds>(chrono::high_resolution_clock::now()-start);
    cerr<<"hashtable_sort "<<duration.count()<<endl;
    prefix_table = vector<uint64>();           // reusing the prefix table for rightwords. The prefixes are different.
    word_symmetry_table = vector<array<uint64,16>>();
    //nlets = static_cast<int>(log(nthreads)/log(3.0)) + 1; // should have 1*3^(nlets-1) = # threads

    {
        array<uint64,16> oldwords = {};
        //setwords(oldwords);
        fill_prefixes( 0,0,0,0,0,0,0,nlets,rightdepth,targ_X,targ_Y,targ_V,oldwords,true );
        //fill_prefixes( 0,0,0,0,0,0,2,nlets,rightdepth,targ_X,targ_Y,targ_V,oldwords,true );

    }

    start = chrono::high_resolution_clock::now();

    {
        // Multi-threaded rightwords
        vector<thread> threads;
        threads.reserve(nthreads);
        int cpu_ind = 0;
        for (auto word : prefix_table) {
            int assigned_cpu = cpus[cpu_ind % nthreads];
            sem.acquire();
            threads.emplace_back( [=, &sem]() {
                cpu_set_t cpuset;
                CPU_ZERO(&cpuset);
                CPU_SET(assigned_cpu, &cpuset);
                int rc = pthread_setaffinity_np(pthread_self(), sizeof(cpu_set_t), &cpuset);
                if (rc != 0) {
                    throw runtime_error("failed to set thread affinity for thread " + to_string(cpu_ind) + " error num " + to_string(rc));
                }
                word_entry(cpu_ind,1,word>>2,nlets-1,word&3,targ_X,targ_Y,targ_V,fw_prune,bw_prune);
                sem.release();
            });
            cpu_ind++;
        }
        for (auto& th : threads) {
            if (th.joinable()) th.join();
        }
    }

    duration = chrono::duration_cast<chrono::seconds>(chrono::high_resolution_clock::now()-start);
    cerr<<"rightwords_time "<<duration.count()<<endl;

    #else

    auto hashptr = make_shared<vector<uint64>>();
    auto start = chrono::high_resolution_clock::now();
    if (left_start == 0 || left_start == 'Y') {
        setidentity(I);
        leftwords(0,0,1,I,0,0,0,0,targ_X,targ_Y,targ_V,hashptr);
    }
    if (left_start == 0 || left_start == 'y') {
        setidentity(I);
        leftwords(0,0,3,I,0,0,0,0,targ_X,targ_Y,targ_V,hashptr);
    }
    auto duration = chrono::duration_cast<chrono::seconds>(chrono::high_resolution_clock::now()-start);
    cerr<<"leftwords_time "<<duration.count()<<endl;
    start = chrono::high_resolution_clock::now();
    hashtable = move(*hashptr);
    duration = chrono::duration_cast<chrono::seconds>(chrono::high_resolution_clock::now()-start);
    cerr<<"hashtable_move "<<duration.count()<<endl;

    if (hashtable.size() == 0) { cerr<<"hashtable empty, exiting."<<endl; exit(0); }
    cerr<<"hashtable_size "<<hashtable.size()<<endl;
    start = chrono::high_resolution_clock::now();
    sort(hashtable.begin(),hashtable.end());
    duration = chrono::duration_cast<chrono::seconds>(chrono::high_resolution_clock::now()-start);
    cerr<<"hashtable_sort "<<duration.count()<<endl;

    start = chrono::high_resolution_clock::now();
    setidentity(I);
    rightwords( 0,0,0,I,0,0,0,0,targ_X,targ_Y,targ_V,oldwords,fw_prune,bw_prune );
    //rightwords( 0,0,2,I,0,0,0,0,targ_X,targ_Y,targ_V,oldwords,fw_prune,bw_prune );

    duration = chrono::duration_cast<chrono::seconds>(chrono::high_resolution_clock::now()-start);
    cerr<<"rightwords_time "<<duration.count()<<endl;

    #endif
    cerr<<"---"<<endl;
    exit(0);
}
