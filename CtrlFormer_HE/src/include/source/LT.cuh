#include "include.cuh"

inline vector<complex<double>> Rot_Vec(vector<complex<double>> input, int k){
  int len = input.size();
  vector<complex<double>> out(len);
  for (int i = 0; i < len; ++i){
    int index = (i+k)%len;
    out[index] = input[i];
  }
  return out;
}

//encode matrix for LT
//assume M's size is n/2*n/2
extern vector<PhantomPlaintext> ecd_matrix(const vector<vector<complex<double>>>& M, 
  PhantomContext& context, double scale, bool switch_flag = false){
  
  PhantomCKKSEncoder phantom_encoder(context);
  Encoder encoder(&context,&phantom_encoder);
  Evaluator evaluator(&context,&phantom_encoder);
  size_t slot_count;
  if (switch_flag) {
    slot_count = SMALL_POLY_DEGREE / 2;
  } else {
    slot_count = encoder.slot_count();
  }

  cout << "[DEBUG] Doing ecd_matrix with slot_count = " << slot_count << endl;

  int M_l = M.size(); 
  int M_n = M[0].size();

  int n1,n2;
  if(M_l >= M_n){
    n1 = M_l;
    n2 = M_n;
  }
  else{
    n1 = M_n;
    n2 = M_l;
  }

  //construct n2 vectors
  vector<vector<complex<double>>> M2(n2, vector<complex<double>>(n1,1));

  #pragma omp parallel for               

  for(int i = 0 ; i < n2 ; ++i){
    for(int j = 0 ; j < n1 ; ++j){
      //index1 = j mod M_l
      int index1 = j;
      while(index1 >= M_l){
        index1 -= M_l;
      }
      //index2 = j+i mod M_n
      int index2 = j+i;
      while(index2 >= M_n){
        index2 -= M_n;
      }

      M2[i][j] = M[index1][index2];
    }
  }

  double sqrt_n2 = sqrt((double)n2);

  //rounding sqrt_n2
  int r_sqrt_n2 = (int)sqrt_n2;
  if(sqrt_n2-(double)r_sqrt_n2 > 0){
    r_sqrt_n2 ++;
  }

  //giant step
  double b = (double)n2/(double)r_sqrt_n2;
  int r_b = (int)b;
  if(b-(double)r_b > 0){
    r_b++;
  }

  //cout <<r_sqrt_n2 <<" "<<r_b<<endl;
  
  vector<PhantomPlaintext> out(slot_count);

  for(int i = 0 ; i < r_sqrt_n2;++i){
    size_t chain_index = 1;
    encoder.encode(M2[i], chain_index, scale, out[i]);

  }

  // #pragma omp parallel for                 

   for(int j = 1; j < r_b-1 ; ++j){
    for (int i = 0; i < r_sqrt_n2; ++i){
      int index = j*r_sqrt_n2+i;
      int index2 = j*r_sqrt_n2;
      while(index2 >= M_n){
        index2 -= M_n;
      }
      size_t chain_index = 1;
      encoder.encode(Rot_Vec(M2[index],index2),chain_index,scale, out[index]);
    }
  }

  for (int i = 0; i < r_sqrt_n2; ++i){
      int index = (r_b-1)*r_sqrt_n2+i;
      if(index >= M_l){
        break;
      }
      int index2 = (r_b-1)*r_sqrt_n2;
      while(index2 >= M_n){
        index2 -= M_n;
      }
      size_t chain_index = 1;
      encoder.encode(Rot_Vec(M2[index],index2),chain_index,scale, out[index]);
  }
/*
  for (int i = 0; i < 10; ++i){
    for (int j = 0 ; j < 5 ; ++j){
      cout <<M2[i][j] <<" ";
    }
    cout <<" ... ";
    for (int j = n1-5 ; j < n1 ; ++j){
      cout <<M2[i][j] <<" ";
    }
    cout <<endl;
  }
*/

/*
  //check the correctness
  bool cor = true;
  for (int i = 0; i < r_sqrt_n2; ++i){
    vector<complex<double>> dcd_result;
    encoder.decode(out[i],dcd_result);
    for (int j = 0; j < slot_count; ++j){
      if (dcd_result[j].real() - M2[i][j].real() > 0.01 || dcd_result[j].real() - M2[i][j].real() < -0.01){
        cor = false;
        cout <<dcd_result[j] <<" "<<M2[i][j]<<endl;
      }
    }
  }
  cout <<"Checking for M2[0] - M2["<<r_sqrt_n2-1<<"]........"<<cor<<endl;
*/
  
  return out;

}

extern vector<vector<complex<double>>> ecd_matrix_vec(const vector<vector<complex<double>>>& M, 
  PhantomContext& context, double scale, bool switch_flag = false){
  
  PhantomCKKSEncoder phantom_encoder(context);
  Encoder encoder(&context,&phantom_encoder);
  Evaluator evaluator(&context,&phantom_encoder);
  size_t slot_count;
  if (switch_flag) {
    slot_count = SMALL_POLY_DEGREE / 2;
  } else {
    slot_count = encoder.slot_count();
  }

  cout << "[DEBUG] Doing ecd_matrix with slot_count = " << slot_count << endl;

  int M_l = M.size(); 
  int M_n = M[0].size();

  int n1,n2;
  if(M_l >= M_n){
    n1 = M_l;
    n2 = M_n;
  }
  else{
    n1 = M_n;
    n2 = M_l;
  }

  //construct n2 vectors
  vector<vector<complex<double>>> M2(n2, vector<complex<double>>(n1,1));

  #pragma omp parallel for               
  for(int i = 0 ; i < n2 ; ++i){
    for(int j = 0 ; j < n1 ; ++j){
      //index1 = j mod M_l
      int index1 = j;
      while(index1 >= M_l){
        index1 -= M_l;
      }
      //index2 = j+i mod M_n
      int index2 = j+i;
      while(index2 >= M_n){
        index2 -= M_n;
      }

      M2[i][j] = M[index1][index2];
    }
  }

  double sqrt_n2 = sqrt((double)n2);

  //rounding sqrt_n2
  int r_sqrt_n2 = (int)sqrt_n2;
  if(sqrt_n2-(double)r_sqrt_n2 > 0){
    r_sqrt_n2 ++;
  }

  //giant step
  double b = (double)n2/(double)r_sqrt_n2;
  int r_b = (int)b;
  if(b-(double)r_b > 0){
    r_b++;
  }

  //cout <<r_sqrt_n2 <<" "<<r_b<<endl;

  vector<vector<complex<double>>> out(slot_count);

  for(int i = 0 ; i < r_sqrt_n2;++i){
    size_t chain_index = 1;
    // encoder.encode(M2[i], chain_index, scale, out[i]);
    out[i] = M2[i];

  }

  #pragma omp parallel for                 
   for(int j = 1; j < r_b-1 ; ++j){
    for (int i = 0; i < r_sqrt_n2; ++i){
      int index = j*r_sqrt_n2+i;
      int index2 = j*r_sqrt_n2;
      while(index2 >= M_n){
        index2 -= M_n;
      }
      // size_t chain_index = 1;
      // encoder.encode(Rot_Vec(M2[index],index2),chain_index,scale, out[index]);
      out[index] = Rot_Vec(M2[index],index2);
    }
  }

  for (int i = 0; i < r_sqrt_n2; ++i){
      int index = (r_b-1)*r_sqrt_n2+i;
      if(index >= M_l){
        break;
      }
      int index2 = (r_b-1)*r_sqrt_n2;
      while(index2 >= M_n){
        index2 -= M_n;
      }
      // size_t chain_index = 1;
      // encoder.encode(Rot_Vec(M2[index],index2),chain_index,scale, out[index]);
      out[index] = Rot_Vec(M2[index],index2);
  }

  // const int base   = (r_b - 1) * r_sqrt_n2;
  // const int i_end  = std::max(0, std::min(r_sqrt_n2, M_l - base)); //
  // const int index2 = (M_n > 0) ? (base % M_n) : 0;                  //

  // #pragma omp parallel for
  // for (int i = 0; i < i_end; ++i) {
  //     const int index = base + i;
  //     // encoder.encode(Rot_Vec(M2[index], index2), chain_index, scale, out[index]);
  //     out[index] = Rot_Vec(M2[index], index2);
  // }

/*
  for (int i = 0; i < 10; ++i){
    for (int j = 0 ; j < 5 ; ++j){
      cout <<M2[i][j] <<" ";
    }
    cout <<" ... ";
    for (int j = n1-5 ; j < n1 ; ++j){
      cout <<M2[i][j] <<" ";
    }
    cout <<endl;
  }
*/

/*
  //check the correctness
  bool cor = true;
  for (int i = 0; i < r_sqrt_n2; ++i){
    vector<complex<double>> dcd_result;
    encoder.decode(out[i],dcd_result);
    for (int j = 0; j < slot_count; ++j){
      if (dcd_result[j].real() - M2[i][j].real() > 0.01 || dcd_result[j].real() - M2[i][j].real() < -0.01){
        cor = false;
        cout <<dcd_result[j] <<" "<<M2[i][j]<<endl;
      }
    }
  }
  cout <<"Checking for M2[0] - M2["<<r_sqrt_n2-1<<"]........"<<cor<<endl;
*/
  
  return out;

}

// extern vector<PhantomPlaintext> ecd_matrix_real(const vector<vector<double>>& m, 
//   PhantomContext& context, double scale){
//   PhantomCKKSEncoder phantom_encoder(context);
//   Encoder encoder(&context,&phantom_encoder);
//   Evaluator evaluator(&context,&phantom_encoder);
//   size_t slot_count = encoder.slot_count();

//   int sq_degree_div_2 = sqrt(slot_count);
  
//   vector<PhantomPlaintext> output(slot_count);

//   //#pragma omp parallel for 

//   for (int i = 0; i < sq_degree_div_2; ++i){
//     //cout <<i <<endl;
//     for (int j = 0 ; j < sq_degree_div_2 ; ++j){
      
//       vector<double> temp(slot_count);

//       for (int k = 0; k < slot_count; ++k){
//         int index_row = (k - i)%(slot_count);
//         if(index_row < 0){
//           index_row += slot_count;
//         }

//         int index_col = (k+j*sq_degree_div_2)%(slot_count);

//         temp[k] = m[index_row][index_col];   

//       }

//       PhantomPlaintext temp_pt;
//       encoder.encode(temp,scale,temp_pt);
//       output[i * sq_degree_div_2 + j] = temp_pt;

//       //cout <<j <<" ";

//     }
//     //cout <<endl;
//   }

//   return output;

// }

//M should be encoded in diag-packing
// extern PhantomCiphertext LT(const PhantomCiphertext & RLWE_ct, const vector<PhantomPlaintext> & M, 
//   PhantomGaloisKey & RotK, PhantomContext& context){

//   PhantomCKKSEncoder phantom_encoder(context);
//   Encoder encoder(&context, &phantom_encoder);
//   Evaluator evaluator(&context,&phantom_encoder);

//   int n2 = M.size();

//   double sqrt_n2 = sqrt((double)n2);
//  // cout <<"sqrt n2 = "<<sqrt_n2<<endl;

//   //rounding sqrt_n2
//   int r_sqrt_n2 = (int)sqrt_n2;
//   if(sqrt_n2-(double)r_sqrt_n2 > 0){
//     r_sqrt_n2 ++;
//   }

//   //b = n/sqrt_n
//   double bb = (double)n2/(double)r_sqrt_n2;
//   int r_b = (int)bb;
//   if(bb-(double)r_b > 0){
//     r_b++;
//   }

//   //cout <<r_sqrt_n2<<" "<<r_b<<endl;

//   //baby step 1

//   vector<PhantomCiphertext> c_g(r_sqrt_n2,RLWE_ct);  

//   // #pragma omp parallel for         

//   for(int i = 1 ; i < r_sqrt_n2 ; ++i){
//     //cout <<r_sqrt_n*i <<" ";
//     evaluator.rotate_vector_inplace(c_g[i], i, RotK);
//   }
//   //cout <<endl;

//   //gaint step

  
//   vector<PhantomCiphertext> output(r_b);

//   // #pragma omp parallel for 
  
//   for (int i = 0; i < r_b; ++i){
//     for (int j = 0; j < r_sqrt_n2; ++j){
//       int index = i*r_sqrt_n2+j;
//       if(index < n2){
//         PhantomPlaintext m = M[i*r_sqrt_n2+j];
//         // while(m.parms_id()!=c_g[j].params_id()) evaluator.mod_switch_to_inplace(m, c_g[j].params_id());
//         evaluator.mod_switch_to_inplace(m, c_g[j].params_id());

//         if(j == 0){
//           evaluator.multiply_plain(c_g[j],m,output[i]);
//           //evaluator.rescale_to_next_inplace(output[i]);
//         }
//         else{
//           PhantomCiphertext temp;
//           evaluator.multiply_plain(c_g[j],m,temp);
//           //evaluator.rescale_to_next_inplace(temp);
//           evaluator.add_inplace(output[i], temp);
//         }
//       }
      
//     }
//     //evaluator.rescale_to_next_inplace(output[i]);
//     int rot_index = i*r_sqrt_n2;
//     //cout <<rot_index<<" ";
//     //while(rot_index >= n2/2){
//     //  rot_index -= n2/2;
//     //}
//     evaluator.rotate_vector_inplace(output[i],rot_index,RotK);
//   }
//   //cout <<endl;

//   PhantomCiphertext out=output[0];

//   for(int i = 1; i < r_b ; ++i){
//     evaluator.add_inplace(out,output[i]);
//   }
//   evaluator.rescale_to_next_inplace(out);



//   return out;

// }


// multi_thread parallel version LT (thread num=4)
extern PhantomCiphertext LT(const PhantomCiphertext & RLWE_ct, const vector<PhantomPlaintext> & M, 
  PhantomGaloisKey & RotK, PhantomContext& context){

  PhantomCKKSEncoder phantom_encoder(context);
  Encoder encoder(&context, &phantom_encoder);
  Evaluator evaluator(&context,&phantom_encoder);

  int n2 = M.size();

  double sqrt_n2 = sqrt((double)n2);
 // cout <<"sqrt n2 = "<<sqrt_n2<<endl;

  //rounding sqrt_n2
  int r_sqrt_n2 = (int)sqrt_n2;
  if(sqrt_n2-(double)r_sqrt_n2 > 0){
    r_sqrt_n2 ++;
  }

  //b = n/sqrt_n
  double bb = (double)n2/(double)r_sqrt_n2;
  int r_b = (int)bb;
  if(bb-(double)r_b > 0){
    r_b++;
  }

  //cout <<r_sqrt_n2<<" "<<r_b<<endl;

  const int max_threads = omp_get_max_threads();
  const int nthreads = std::max(1, std::min(max_threads, 8));

  if (stream_pool.size() < static_cast<size_t>(nthreads))
  {
    stream_pool.reserve(nthreads);
    for (size_t i = stream_pool.size(); i < static_cast<size_t>(nthreads); ++i)
    {
      stream_pool.emplace_back();
    }
  }
  if (nthreads == 1)
  {
    stream_pool[0] = *phantom::util::global_variables::default_stream;
  }

  //baby step 1
  // vector<PhantomCiphertext> c_g(r_sqrt_n2);
  vector<PhantomCiphertext> c_g(r_sqrt_n2);
  for (int i = 0; i < r_sqrt_n2; ++i){
    c_g[i] = deep_copy_cipher(RLWE_ct, context);
  }  

  // #pragma omp parallel for         
  #pragma omp parallel num_threads(nthreads)
  {

    PhantomCKKSEncoder phantom_encoder_local(context);
    fhe::Encoder encoder_local(&context, &phantom_encoder_local);
    fhe::Evaluator evaluator_local(&context, &phantom_encoder_local);

    const int tid = omp_get_thread_num();
    auto &stream = stream_pool[tid]; 
    
    #pragma omp for schedule(static)
    for(int i = 1 ; i < r_sqrt_n2 ; ++i){
      //cout <<r_sqrt_n*i <<" ";
      evaluator_local.rotate_vector_inplace(c_g[i], i, RotK, stream);
    }
  cudaStreamSynchronize(stream.get_stream());
  }
  //cout <<endl;

  //gaint step
  vector<PhantomCiphertext> output(r_b);

  vector<PhantomCiphertext> acc_vec(r_b);
  for (int i = 0; i < r_b; ++i){
      PhantomCiphertext acc; bool acc_initialized = false;
      // acc = RLWE_ct; // just to init
      for (int j = 0; j < r_sqrt_n2; ++j){
        int index = i*r_sqrt_n2+j;
        if(index < n2){
          PhantomPlaintext m = M[i*r_sqrt_n2+j];
          // while(m.parms_id()!=c_g[j].params_id()) evaluator.mod_switch_to_inplace(m, c_g[j].params_id());
          evaluator.mod_switch_to_inplace(m, c_g[j].params_id());

          PhantomCiphertext temp;
          evaluator.multiply_plain(c_g[j],m, temp);

          if (!acc_initialized) {
              acc = std::move(temp);
              acc_initialized = true;
          } else {
              evaluator.add_inplace(acc, temp);
          }
        
        }
        
      }
      acc_vec[i] = std::move(acc);
  }

  #pragma omp parallel num_threads(nthreads)
  {

    PhantomCKKSEncoder phantom_encoder_local(context);
    fhe::Encoder encoder_local(&context, &phantom_encoder_local);
    fhe::Evaluator evaluator_local(&context, &phantom_encoder_local);

    const int tid = omp_get_thread_num();
    auto &stream = stream_pool[tid]; 
    
    #pragma omp for schedule(static)
    for (int i = 0; i < r_b; ++i){
    //evaluator.rescale_to_next_inplace(output[i]);
    // int rot_index = i*r_sqrt_n2;
    //cout <<rot_index<<" ";
    //while(rot_index >= n2/2){
    //  rot_index -= n2/2;
    //}

    evaluator_local.rotate_vector_inplace(acc_vec[i], i*r_sqrt_n2, RotK, stream);
    output[i] = std::move(acc_vec[i]);
  }
  cudaStreamSynchronize(stream.get_stream());
  }
  //cout <<endl;
  
  PhantomCiphertext out=output[0];
  for(int i = 1; i < r_b ; ++i){
    evaluator.add_inplace(out,output[i]);
  }
  evaluator.rescale_to_next_inplace(out);

  return out;

}


extern PhantomCiphertext LT(const PhantomCiphertext & RLWE_ct, const vector<vector<complex<double>>> & M, 
  PhantomGaloisKey & RotK, PhantomContext& context, double &encoding_timer){

  PhantomCKKSEncoder phantom_encoder(context);
  Encoder encoder(&context, &phantom_encoder);
  Evaluator evaluator(&context,&phantom_encoder);

  int n2 = M.size();

  double sqrt_n2 = sqrt((double)n2);
 // cout <<"sqrt n2 = "<<sqrt_n2<<endl;

  //rounding sqrt_n2
  int r_sqrt_n2 = (int)sqrt_n2;
  if(sqrt_n2-(double)r_sqrt_n2 > 0){
    r_sqrt_n2 ++;
  }

  //b = n/sqrt_n
  double bb = (double)n2/(double)r_sqrt_n2;
  int r_b = (int)bb;
  if(bb-(double)r_b > 0){
    r_b++;
  }

  //cout <<r_sqrt_n2<<" "<<r_b<<endl;

  //baby step 1

  vector<PhantomCiphertext> c_g(r_sqrt_n2,RLWE_ct);  

  // #pragma omp parallel for         

  for(int i = 1 ; i < r_sqrt_n2 ; ++i){
    //cout <<r_sqrt_n*i <<" ";
    evaluator.rotate_vector_inplace(c_g[i], i, RotK);
  }

  //cout <<endl;

  //gaint step

  
  vector<PhantomCiphertext> output(r_b);

  // #pragma omp parallel for 

  for (int i = 0; i < r_b; ++i){
    for (int j = 0; j < r_sqrt_n2; ++j){
      int index = i*r_sqrt_n2+j;
      if(index < n2){
        // PhantomPlaintext m = M[i*r_sqrt_n2+j];
        auto start = chrono::high_resolution_clock::now();
        PhantomPlaintext m;
        encoder.encode(M[i*r_sqrt_n2+j], c_g[j].params_id(), c_g[j].scale(), m);
        auto end = chrono::high_resolution_clock::now();
        encoding_timer += chrono::duration<double>(end - start).count();
        // while(m.parms_id()!=c_g[j].params_id()) evaluator.mod_switch_to_inplace(m, c_g[j].params_id());
        // evaluator.mod_switch_to_inplace(m, c_g[j].params_id());

        if(j == 0){
          evaluator.multiply_plain(c_g[j],m,output[i]);
          //evaluator.rescale_to_next_inplace(output[i]);
        }
        else{
          PhantomCiphertext temp;
          evaluator.multiply_plain(c_g[j],m,temp);
          //evaluator.rescale_to_next_inplace(temp);
          evaluator.add_inplace(output[i], temp);
        }
      }
      
    }

    //evaluator.rescale_to_next_inplace(output[i]);
    int rot_index = i*r_sqrt_n2;
    //cout <<rot_index<<" ";
    //while(rot_index >= n2/2){
    //  rot_index -= n2/2;
    //}
    evaluator.rotate_vector_inplace(output[i],rot_index,RotK);
  }

  //cout <<endl;

  PhantomCiphertext out=output[0];

  for(int i = 1; i < r_b ; ++i){
    evaluator.add_inplace(out,output[i]);
  }
  evaluator.rescale_to_next_inplace(out);



  return out;

}









// using namespace std;
// using namespace seal;

// //encode matrix for LT
// //assume m's size is n/2*n/2
// extern vector<Plaintext> ecd_matrix(const vector<vector<complex<double>>>& m, 
//   const SEALContext& seal_context, double scale){
  
//   CKKSEncoder encoder(seal_context);
//   Evaluator evaluator(seal_context,encoder);
//   size_t slot_count = encoder.slot_count();

//   int sq_degree_div_2 = sqrt(slot_count);
  
//   vector<Plaintext> output(slot_count);

//   #pragma omp parallel for 

//   for (int i = 0; i < sq_degree_div_2; ++i){
//     for (int j = 0 ; j < sq_degree_div_2 ; ++j){

//       vector<complex<double>> temp(slot_count);

//       for (int k = 0; k < slot_count; ++k){
//         int index_row = (k - i)%(slot_count);
//         if(index_row < 0){
//           index_row += slot_count;
//         }

//         int index_col = (k+j*sq_degree_div_2)%(slot_count);

//         temp[k] = m[index_row][index_col];   

//       }

//       Plaintext temp_pt;
//       encoder.encode(temp,scale,temp_pt);
//       output[i * sq_degree_div_2 + j] = temp_pt;
//     }
//   }

//   return output;

// }

// extern vector<Plaintext> ecd_matrix_real(const vector<vector<double>>& m, 
//   const SEALContext& seal_context, double scale){
//   CKKSEncoder encoder(seal_context);
//   Evaluator evaluator(seal_context,encoder);
//   size_t slot_count = encoder.slot_count();

//   int sq_degree_div_2 = sqrt(slot_count);
  
//   vector<Plaintext> output(slot_count);

//   //#pragma omp parallel for 

//   for (int i = 0; i < sq_degree_div_2; ++i){
//     //cout <<i <<endl;
//     for (int j = 0 ; j < sq_degree_div_2 ; ++j){
      
//       vector<double> temp(slot_count);

//       for (int k = 0; k < slot_count; ++k){
//         int index_row = (k - i)%(slot_count);
//         if(index_row < 0){
//           index_row += slot_count;
//         }

//         int index_col = (k+j*sq_degree_div_2)%(slot_count);

//         temp[k] = m[index_row][index_col];   

//       }

//       Plaintext temp_pt;
//       encoder.encode(temp,scale,temp_pt);
//       output[i * sq_degree_div_2 + j] = temp_pt;

//       //cout <<j <<" ";

//     }
//     //cout <<endl;
//   }

//   return output;

// }

// // //M should be encoded in diag-packing
// // extern Ciphertext LT(const Ciphertext & RLWE_ct, const vector<Plaintext> & M, 
// //   const GaloisKeys & RotK, const SEALContext& seal_context){

// //   CKKSEncoder encoder(seal_context);
// //   Evaluator evaluator(seal_context,encoder);

// //   int n = M.size();

// //   double sqrt_n = sqrt((double)n);
// //  // cout <<"sqrt n = "<<sqrt_n<<endl;

// //   //rounding sqrt_n
// //   int r_sqrt_n = (int)sqrt_n;
// //   if(sqrt_n-(double)r_sqrt_n > 0){
// //     r_sqrt_n ++;
// //   }

// //   //b = n/sqrt_n
// //   double bb = (double)n/(double)r_sqrt_n;
// //   int r_b = (int)bb;
// //   if(bb-(double)r_b > 0){
// //     r_b++;
// //   }

// //   //baby step 1

// //   vector<Ciphertext> c_g(r_sqrt_n,RLWE_ct);  

// //   #pragma omp parallel for         

// //   for(int i = 1 ; i < r_sqrt_n ; ++i){
// //     evaluator.rotate_vector_inplace(c_g[i], r_sqrt_n * i, RotK);
// //   }

// //   //gaint step

// //   vector<Ciphertext> output(r_b);

// //   #pragma omp parallel for 
  
// //   for (int i = 0; i < r_b; ++i){
// //     for (int j = 0; j < r_sqrt_n; ++j){
// //       Plaintext m = M[i*r_sqrt_n+j];
// //       while(m.parms_id()!=c_g[j].parms_id()) evaluator.mod_switch_to_inplace(m, c_g[j].parms_id());

// //       if(j == 0){
// //         evaluator.multiply_plain(c_g[j],m,output[i]);
// //       }
// //       else{
// //         Ciphertext temp;
// //         evaluator.multiply_plain(c_g[j],m,temp);
// //         evaluator.add_inplace(output[i], temp);
// //       }
// //     }
// //   }


// //   for (int i = r_b-1; i > 0; --i) {
// //     evaluator.rotate_vector_inplace(output[i], 1, RotK);
// //     evaluator.add_inplace(output[i-1], output[i]);
// //   }

// //   evaluator.rescale_to_next_inplace(output[0]);

// //   return output[0];

// // }