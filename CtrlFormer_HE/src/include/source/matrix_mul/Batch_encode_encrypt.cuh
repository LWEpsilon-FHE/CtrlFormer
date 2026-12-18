#include "include.cuh"

using namespace std;
using namespace phantom::util;
using namespace phantom::arith;
using namespace fhe;

// Interlaced batching, column-encoded.
// In BERT, num_X = 128, num_row = 128, num_col = 768
// Output: 768 Ciphertexts
vector<PhantomCiphertext> batch_input(const vector<vector<vector<double>>> &X,
                                      int num_X, int num_row, int num_col, double scale,
                                      PhantomContext &context, PhantomPublicKey &pk)
{

  PhantomCKKSEncoder phantom_encoder(context);
  Encoder encoder(&context, &phantom_encoder);
  Encryptor encryptor(&context, &pk);
  size_t slot_count = encoder.slot_count();
  // cout <<"slot count = "<<slot_count<<endl;

  vector<PhantomCiphertext> output(num_col);

  // #pragma omp parallel for
  for (int i = 0; i < num_col; ++i)
  {
    vector<double> vec(slot_count, 0);
    for (int j = 0; j < num_X; ++j)
    {
      for (int k = 0; k < num_row; ++k)
      {
        vec[num_X * k + j] = X[j][k][i];
      }
    }

    PhantomPlaintext ecd_vec;
    encoder.encode(vec, scale, ecd_vec);
    encryptor.encrypt(ecd_vec, output[i]);
  }

  return output;
}

// using phantom::util::cuda_stream_wrapper;
// using std::vector;

// // #include "Ct_pt_matrix_mul.cuh"



// // static inline void bridge_to_default(const cuda_stream_wrapper &sw) {
// //   auto dst = phantom::util::global_variables::default_stream->get_stream();


// //   cudaEvent_t ev;
// //   cudaEventCreateWithFlags(&ev, cudaEventDisableTiming);



// // }

// vector<PhantomCiphertext> batch_input(const vector<vector<vector<double>>> &X,
//                                       int num_X, int num_row, int num_col, double scale,
//                                       PhantomContext &context, PhantomPublicKey &pk)
// {
//   // cudaSetDevice(1);
//   const int max_threads = omp_get_max_threads();
//   const int nthreads = std::max(1, std::min(max_threads, num_col));
//   // cout <<"Using "<<nthreads<<" threads for batch encoding and encryption."<<endl;


//   if (nthreads == 1)
//   {
//     stream_pool.reserve(nthreads);
//     stream_pool[0] = *phantom::util::global_variables::default_stream;
//   }
//   else if (stream_pool.size() < static_cast<size_t>(nthreads))
//   {
//     stream_pool.reserve(nthreads);
//     for (size_t i = stream_pool.size(); i < static_cast<size_t>(nthreads); ++i)
//     {

//     }
//   }

//   // PhantomCKKSEncoder phantom_encoder(context);
//   // Encoder encoder(&context, &phantom_encoder);
//   // Encryptor encryptor(&context, &pk);
//   // size_t slot_count = encoder.slot_count();
//   // cout <<"slot count = "<<slot_count<<endl;

//   vector<PhantomCiphertext> output(num_col);

// #pragma omp parallel num_threads(nthreads)
//   {
//     // cudaSetDevice(1);
//     PhantomCKKSEncoder phantom_encoder_local(context);
//     fhe::Encoder encoder_local(&context, &phantom_encoder_local);
//     fhe::Encryptor encryptor_local(&context, &pk);
//     size_t slot_count = encoder_local.slot_count();

//     const int tid = omp_get_thread_num();


// #pragma omp for schedule(static)
//     for (int i = 0; i < num_col; ++i)
//     {
//       vector<double> vec(slot_count, 0);
//       for (int j = 0; j < num_X; ++j)
//       {
//         for (int k = 0; k < num_row; ++k)
//         {
//           vec[num_X * k + j] = X[j][k][i];
//         }
//       }

//       PhantomPlaintext ecd_vec;
//       encoder_local.encode(vec, scale, ecd_vec, stream);
//       encryptor_local.encrypt(ecd_vec, output[i], stream);
//     }
//   }
//   cudaDeviceSynchronize();
//   // stream_pool.clear();

//   return output;
// }

vector<int> bias_vec(const vector<int> &lengths, int num_X, int num_row)
{
  vector<int> output(num_X * num_row, 0);
  for (int i = 0; i < num_X; ++i)
  {
    // input X_i has size lengths[i] * num_col
    for (int j = 0; j < lengths[i]; ++j)
    {
      output[j * num_X + i] = 1;
    }
  }
  return output;
}