#ifndef INCLUDE_H
#define INCLUDE_H

#pragma once

// intel hexl library
//  #include "hexl/hexl.hpp"

// SEAL library
//  #include "seal/seal.h"

// PhantomFHE
#include "phantom.h"

// evaluator
// #include "ckks_evaluator.cuh"
#include "source/ckks_evaluator_parallel.cuh"

// C++
#include <iostream>
#include <vector>
#include <ctime>
#include <sys/time.h>
#include <time.h>
#include <unistd.h>
#include <fstream>
#include <cstdlib>
#include <cstddef>
#include <cstring>
#include <functional>
#include <condition_variable>
#include <chrono>
#include <thread>
#include <cstdint>
#include <algorithm>
#include <cmath>
#include <omp.h>
#include <string>
#include <memory>
#include <limits>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <iomanip>

#include <chrono>

#include <cstdint>
static inline std::size_t ciphertext_device_bytes(const PhantomCiphertext &ct)
{
    
    if (ct.data() == nullptr)
        return 0;
    return ct.size() * ct.coeff_modulus_size() * ct.poly_modulus_degree() * sizeof(uint64_t);
}

static inline std::size_t output_device_bytes(const std::vector<PhantomCiphertext> &output)
{
    std::size_t total = 0;
    for (const auto &ct : output)
        total += ciphertext_device_bytes(ct);
    return total;
}


static inline void print_output_mem(const std::vector<PhantomCiphertext> &output)
{
    const double MB = 1024.0 * 1024.0;
    std::size_t total = output_device_bytes(output);
    std::cout << "[GPU] output device memory ~ " << (total / MB) << " MB" << std::endl;
}

static inline void print_output_mem(const std::vector<std::vector<PhantomCiphertext>> &output)
{
    const double MB = 1024.0 * 1024.0;
    std::size_t total = 0;
    for (const auto &vec_ct : output)
        total += output_device_bytes(vec_ct);
    std::cout << "[GPU] output device memory ~ " << (total / MB) << " MB" << std::endl;
}

static inline void print_cuda_meminfo(const char *tag)
{
    size_t free_b = 0, total_b = 0;
    cudaMemGetInfo(&free_b, &total_b);
    const double MB = 1024.0 * 1024.0;
    std::cout << tag << " Free: " << free_b / MB << " MB, Total: " << total_b / MB << " MB\n";
}

using phantom::util::cuda_stream_wrapper;
using std::vector;
vector<cuda_stream_wrapper> stream_pool; 


static inline void bridge_to_default(const cuda_stream_wrapper &sw)
{
    auto dst = phantom::util::global_variables::default_stream->get_stream();
    if (sw.get_stream() == dst)
        return; 

    cudaEvent_t ev;
    cudaEventCreateWithFlags(&ev, cudaEventDisableTiming);
    cudaEventRecord(ev, sw.get_stream()); 
    cudaStreamWaitEvent(dst, ev, 0);      
    cudaEventDestroy(ev);                
}

PhantomCiphertext deep_copy_cipher(const PhantomCiphertext &src,
                                   const PhantomContext &context,
                                   phantom::util::cuda_stream_wrapper &stream = *phantom::util::global_variables::default_stream)
{
    PhantomCiphertext dst;

    dst.set_chain_index(src.chain_index());
    dst.set_poly_modulus_degree(src.poly_modulus_degree());
    dst.set_coeff_modulus_size(src.coeff_modulus_size());
    dst.set_scale(src.scale());
    dst.set_correction_factor(src.correction_factor());
    dst.set_ntt_form(src.is_ntt_form());
    dst.SetNoiseScaleDeg(src.GetNoiseScaleDeg());

    dst.reinit_like(src.size(),
                    src.coeff_modulus_size(),
                    src.poly_modulus_degree(),
                    stream.get_stream());

    size_t count = src.size() * src.coeff_modulus_size() * src.poly_modulus_degree();
    cudaMemcpyAsync(dst.data(), src.data(),
                    count * sizeof(uint64_t),
                    cudaMemcpyDeviceToDevice,
                    stream.get_stream());

    return dst;
}

vector<PhantomCiphertext> deep_copy_cipher(const vector<PhantomCiphertext> &src,
                                           const PhantomContext &context,
                                           phantom::util::cuda_stream_wrapper &stream = *phantom::util::global_variables::default_stream)
{
    vector<PhantomCiphertext> dst(src.size());

    for (size_t i = 0; i < src.size(); i++)
    {
       
        dst[i].set_chain_index(src[i].chain_index());
        dst[i].set_poly_modulus_degree(src[i].poly_modulus_degree());
        dst[i].set_coeff_modulus_size(src[i].coeff_modulus_size());
        dst[i].set_scale(src[i].scale());
        dst[i].set_correction_factor(src[i].correction_factor());
        dst[i].set_ntt_form(src[i].is_ntt_form());
        dst[i].SetNoiseScaleDeg(src[i].GetNoiseScaleDeg());

       
        dst[i].reinit_like(src[i].size(),
                           src[i].coeff_modulus_size(),
                           src[i].poly_modulus_degree(),
                           stream.get_stream());

        
        size_t count = src[i].size() * src[i].coeff_modulus_size() * src[i].poly_modulus_degree();
        cudaMemcpyAsync(dst[i].data(), src[i].data(),
                        count * sizeof(uint64_t),
                        cudaMemcpyDeviceToDevice,
                        stream.get_stream());
    }

    return dst;
}

PhantomPlaintext deep_copy_plain(const PhantomPlaintext &src,
                                 const PhantomContext &context,
                                 phantom::util::cuda_stream_wrapper &stream = *phantom::util::global_variables::default_stream)
{
    PhantomPlaintext dst;

    dst.set_parms_id(src.parms_id());
    dst.set_chain_index(src.chain_index());
    dst.set_poly_modulus_degree(src.poly_modulus_degree());
    dst.set_coeff_modulus_size(src.coeff_modulus_size());
    dst.set_scale(src.scale());

    dst.reinit_like(src.coeff_modulus_size(),
                    src.poly_modulus_degree(),
                    stream.get_stream());

    size_t count = src.coeff_modulus_size() * src.poly_modulus_degree();
    cudaMemcpyAsync(dst.data(), src.data(),
                    count * sizeof(uint64_t),
                    cudaMemcpyDeviceToDevice,
                    stream.get_stream());

    return dst;
}   

vector<PhantomPlaintext> deep_copy_plain(const vector<PhantomPlaintext> &src,
                                           const PhantomContext &context,
                                           phantom::util::cuda_stream_wrapper &stream = *phantom::util::global_variables::default_stream)
{
    vector<PhantomPlaintext> dst(src.size());

    for (size_t i = 0; i < src.size(); i++)
    {
       
        dst[i].set_parms_id(src[i].parms_id());
        dst[i].set_chain_index(src[i].chain_index());
        dst[i].set_poly_modulus_degree(src[i].poly_modulus_degree());
        dst[i].set_coeff_modulus_size(src[i].coeff_modulus_size());
        dst[i].set_scale(src[i].scale());


       
        dst[i].reinit_like(src[i].coeff_modulus_size(),
                           src[i].poly_modulus_degree(),
                           stream.get_stream());

        
        size_t count = src[i].coeff_modulus_size() * src[i].poly_modulus_degree();
        cudaMemcpyAsync(dst[i].data(), src[i].data(),
                        count * sizeof(uint64_t),
                        cudaMemcpyDeviceToDevice,
                        stream.get_stream());
    }

    return dst;
}

#include <complex>
#include <cassert>
using namespace std;

const complex<double> i(0.0,1.0);
const vector<complex<double>> coeff25{
        0.18062800362446218561/2.0 + 8.4301680513910193717e-16/2.0 * i,
        -2.6814708645607593834e-17 + 0.18179610866713943884 * i,
        0.17136920383910317356 + 1.2419444004281411103e-16 * i,
        -3.3224364878877831627e-17 + 0.1992516324333585831 * i,
        0.1409257969070405736 + -6.0215486081364422323e-17 * i,
        -1.7123778854388006404e-16 + 0.2279608000326154571 * i,
        0.082876055856842240077 + -4.2903533832972150134e-16 * i,
        5.2035823860741581761e-16 + 0.25328585722348251341 * i,
        -0.0074221436141012411825 + 3.4247557708776012808e-16 * i,
        2.8161324496450605368e-16 + 0.25026180386150653767 * i,
        -0.12213370469086201608 + 6.6613381477509392425e-16 * i,
        -1.646517197537308471e-18 + 0.18805961883854194205 * i,
        -0.22748947981900527471 + 2.5215234796571353773e-16 * i,
        3.218353079329174737e-16 + 0.049028290014482729664 * i,
        -0.2599503538007409964 + -3.9516412740895400531e-16 * i,
        1.8358666752540989982e-16 + -0.13631998925663849076 * i,
        -0.15580955316508710018 + 2.182811370449460417e-16 * i,
        -1.275933219720161277e-15 + -0.26328503536051234279 * i,
        0.072143391454352293057 + 5.2688550321193871073e-17 * i,
        -1.2836953722228372499e-16 + -0.19714884575899777053 * i,
        0.26291684848498231286 + -6.6613381477509392425e-16 * i,
        5.2335725207435874885e-16 + 0.070656057015580170377 * i,
        0.18734869635645157171 + 5.1559509957168287461e-16 * i,
        8.4207593816908057127e-16 + 0.28057105360851963827 * i,
        -0.14130673136093591102 + 4.8925082441108591134e-16 * i,
        6.7924714816976604587e-16 + 0.10785042803474780004 * i,
        -0.27862616125139233469 + 1.3924831156315523078e-15 * i,
        3.5447163095553195164e-16 + -0.26109773253640045088 * i,
        0.080408993503119960411 + 2.2580807280511657447e-16 * i,
        7.2352669994639438447e-16 + -0.14643223302221275439 * i,
        0.29668323276411645573 + 1.038717134903536282e-15 * i,
        -4.0616051012107820157e-16 + 0.3068663560359553566 * i,
        -0.18780259775854354909 + -1.0914056852247302085e-16 * i,
        8.2155327738549053833e-16 + 0.00079570762613815216712 * i,
        -0.18913992462719783627 + 8.5430720877935773631e-16 * i,
        -2.6250188463594802028e-16 + -0.32672007924592583183 * i,
        0.39325017030968856258 + -1.1742019785866062661e-15 * i,
        5.4590865726205724107e-16 + 0.39429032240354472405 * i,
        -0.34974835496435485727 + -2.1865748383295454862e-15 * i,
        1.4363510381087962742e-15 + -0.28258610069142042764 * i,
        0.21153933021645898727 + 9.6909297912195875534e-16 * i,
        -8.4795635673171386162e-17 + 0.14835828410599483096 * i,
        -0.098249509728547942955 + 7.5269357601705524822e-16 * i,
        -9.95937089860379409e-16 + -0.061801586436542474412 * i,
        0.037094235170279959979 + 3.6129291648818655859e-16 * i,
        3.0772230338259767547e-16 + 0.021322944460262581445 * i,
        -0.011774353804613129151 + -7.9973692451812127519e-16 * i,
        -1.019194145275593827e-15 + -0.0062615496337558784398 * i,
        0.0032138570962525446484 + 1.4978602162739399637e-15 * i,
        5.9362825389782596455e-17 + 0.0015951094513298280479 * i,
        -0.00076681754685429799698 + 1.6897970781582891407e-15 * i,
        -7.4178539958337061665e-16 + -0.00035757527803138584171 * i,
        0.00016195195640400752621 + 5.6546104898281280206e-16 * i,
        1.1257326285841017359e-15 + 7.1327121189517490407e-05 * i,
        -3.0582578261238026294e-05 + 8.8629668576008259915e-16 * i,
        1.0524405617240816361e-15 + -1.2770480552385539465e-05 * i,
        5.2199382988430785755e-06 + -5.6922451686289806844e-16 * i,
        6.4813238345023286309e-17 + 2.028849383161462318e-06 * i,
        -9.1760095736556924413e-07 + 1.0884654759434134894e-15 * i};

const size_t SMALL_POLY_DEGREE = 16384;
const size_t FUNCBOOT_LEVEL = 23;

// source code
#include "source/bootstrapping/Bootstrapper.cuh"
#include "source/utils.cuh"
#include "source/utils_fhe.cuh"
#include "source/Parms_n_Results.cuh"
#include "source/matrix_mul/Batch_encode_encrypt.cuh"
#include "source/matrix_mul/Ct_pt_matrix_mul.cuh"
#include "source/matrix_mul/Ct_ct_matrix_mul.cuh"

// test code
#include "test/test_phantom_ckks.cuh"
#include "test/matrix_mul/test_batch_encode_encrypt.cuh"
#include "test/matrix_mul/test_ct_pt_matrix_mul.cuh"
#include "test/matrix_mul/test_ct_ct_matrix_mul.cuh"

// new
#include "source/RLWE.cuh"
#include "source/LT.cuh"
#include "source/S2C.cuh"
#include "source/C2S.cuh"
#include "source/ModRaise.cuh"
#include "source/PolyEval.cuh"
#include "source/PolyEval_2.cuh"
#include "source/FuncBoot_v2_2ct.cuh"
#include "source/FuncBoot_v2.cuh"
#include "source/FuncBoot_v2_out1.cuh"
#include "source/FuncBoot_v2_2ct_parallel.cuh"

#include "source/layer_wise/CtrlFormer_Layer.cuh"

#include "test/matrix_mul/test_ct_pt_matrix_mul_cplx.cuh"

// #include "test/test_ckks_s2c_mem_v2.cuh"
#include "test/functional_boostrapping/test_ckks_funcboot_v2_2ct.cuh"
#include "test/functional_boostrapping/test_ckks_funcboot_v2.cuh"
#include "test/functional_boostrapping/test_ckks_funcboot_v2_out1.cuh"
#include "test/functional_boostrapping/test_ckks_funcboot_v2_2ct_parallel.cuh"

#include "test/test_CtrlFormer.cuh"

#endif
