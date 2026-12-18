#include "include.cuh"

static vector<vector<complex<double>>> build_dft_matrix(size_t N){
  const double PI = acos(-1); // π
    complex<double> psi = std::polar(1.0, PI / N); // 2N-th primitive root of unity

    // Create and fill the matrix
    int rows = N / 2;
    vector<vector<complex<double>>> matrix(rows, vector<complex<double>>(N));

    #pragma omp parallel for
    for (int i = 0; i < rows; ++i) {
        long long pow5i = 1;
        for (int k = 0; k < i; ++k) {
            pow5i *= 5; // Compute 5^i
           // while (pow5i >= 2*N) {
           //   pow5i -= (2*N);
           // }
            if (pow5i >= 2*N){
                long long tmp = pow5i/(2*N);
                pow5i -= tmp*(2*N);
            }
        }
        for (int j = 0; j < N; ++j) {
            long long exponent = pow5i * j;
            matrix[i][j] = pow(psi, exponent);
            if (matrix[i][j].real() > 10 || matrix[i][j].imag()>10){
              cout <<"ERROR. Dcd matrix generation is not correct. "<<endl;
              cout <<i <<" "<<j <<": "<<matrix[i][j]<<endl;
            }
        }
    }

    return matrix;
}


vector<PhantomPlaintext> ecd_dcd_matrix(int degree, double scale, const vector<vector<complex<double>>>& dcdmatrix, 
  PhantomContext& context, int index){

  vector<vector<complex<double>>> m(degree/2, vector<complex<double>>(degree/2));

  if(index == 0){
    
    for (int i = 0; i < degree/2; ++i){
      for (int j = 0; j < degree/2; ++j){
        m[i][j] = dcdmatrix[i][j];
        if (m[i][j].real() > 10 || m[i][j].imag()>10){
          cout <<"ERROR. Dcd matrix copy is not correct. "<<endl;
        }
      }
    }

  }

  else if(index == 1){
    for (int i = 0; i < degree/2; ++i){
      for (int j = 0; j < degree/2; ++j){
        m[i][j] = dcdmatrix[i][j+(degree/2)];
      }
    }
  }

  else{
    cout << "Error. Wrong index in ecd dcd matrix. "<<endl;
  }

  vector<PhantomPlaintext> output=ecd_matrix(m,context,scale);

  return output;

}

extern PhantomCiphertext Slot_to_coeff(const PhantomCiphertext & RLWE_ct_1, const PhantomCiphertext & RLWE_ct_2, 
  const vector<PhantomPlaintext> & M1, const vector<PhantomPlaintext> & M2,
PhantomGaloisKey & RotK, PhantomContext& context, PhantomSecretKey & sk){

  PhantomCKKSEncoder phantom_encoder(context);
  Encoder encoder(&context,&phantom_encoder);
  Evaluator evaluator(&context,&phantom_encoder);
  int slot_count = M1.size();
  int sq_degree_div_2 = sqrt(slot_count);

  PhantomCiphertext LT1 = LT(RLWE_ct_1, M1, RotK, context);
  PhantomCiphertext LT2 = LT(RLWE_ct_2, M2, RotK, context);



  evaluator.add_inplace(LT1,LT2);

  // // DEBUG
  // Decryptor decryptor(&context, &sk);
  // PhantomPlaintext dcd_pt1;
  // decryptor.decrypt(LT1, dcd_pt1);
  // cout << "LT1 decrypted. "<<endl;
  // vector<double> dcd_result1;
  // encoder.decode(dcd_pt1, dcd_result1);
  // cout << "LT1 dcd_result1[0-9]: ";
  // for (int i = 0; i < 10; ++i){
  //   cout << dcd_result1[i] << " ";
  // }
  // cout << endl;

  return LT1;

}

extern PhantomCiphertext Slot_to_coeff_single(const PhantomCiphertext & RLWE_ct_1, const vector<PhantomPlaintext> & M1,
PhantomGaloisKey & RotK, PhantomContext& context, const PhantomSecretKey & sk){

  PhantomCKKSEncoder phantom_encoder(context);
  Encoder encoder(&context,&phantom_encoder);
  Evaluator evaluator(&context, &phantom_encoder);
  int slot_count = M1.size();
  int sq_degree_div_2 = sqrt(slot_count);

  PhantomCiphertext LT1 = LT(RLWE_ct_1, M1, RotK, context);
  //PhantomCiphertext LT2 = LT(RLWE_ct_2, M2, RotK, context);

  //evaluator.add_inplace(LT1,LT2);

  return LT1;

}









// using namespace std;
// using namespace seal;

// static vector<vector<complex<double>>> build_dft_matrix(size_t N){
//   const double PI = acos(-1); // π
//     complex<double> psi = polar(1.0, PI / N); // 2N-th primitive root of unity

//     // Create and fill the matrix
//     int rows = N / 2;
//     vector<vector<complex<double>>> matrix(rows, vector<complex<double>>(N));

//     for (int i = 0; i < rows; ++i) {
//         long long pow5i = 1;
//         for (int k = 0; k < i; ++k) {
//             pow5i *= 5; // Compute 5^i
//             while (pow5i >= 2*N) {
//               pow5i -= (2*N);
//             }
//         }
//         for (int j = 0; j < N; ++j) {
//             long long exponent = pow5i * j;
//             matrix[i][j] = pow(psi, exponent);
//             if (matrix[i][j].real() > 10 || matrix[i][j].imag()>10){
//               cout <<"ERROR. Dcd matrix generation is not correct. "<<endl;
//               cout <<i <<" "<<j <<": "<<matrix[i][j]<<endl;
//             }
//         }
//     }

//     return matrix;
// }


// vector<Plaintext> ecd_dcd_matrix(int degree, double scale, const vector<vector<complex<double>>>& dcdmatrix, 
//   const SEALContext& seal_context, int index){

//   vector<vector<complex<double>>> m(degree/2, vector<complex<double>>(degree/2));

//   if(index == 0){
    
//     for (int i = 0; i < degree/2; ++i){
//       for (int j = 0; j < degree/2; ++j){
//         m[i][j] = dcdmatrix[i][j];
//         if (m[i][j].real() > 10 || m[i][j].imag()>10){
//           cout <<"ERROR. Dcd matrix copy is not correct. "<<endl;
//         }
//       }
//     }

//   }

//   else if(index == 1){
//     for (int i = 0; i < degree/2; ++i){
//       for (int j = 0; j < degree/2; ++j){
//         m[i][j] = dcdmatrix[i][j+(degree/2)];
//       }
//     }
//   }

//   else{
//     cout << "Error. Wrong index in ecd dcd matrix. "<<endl;
//   }

//   vector<Plaintext> output=ecd_matrix(m,seal_context,scale);

//   return output;

// }

// extern Ciphertext Slot_to_coeff(const Ciphertext & RLWE_ct_1, const Ciphertext & RLWE_ct_2, 
//   const vector<Plaintext> & M1, const vector<Plaintext> & M2,
// const GaloisKeys & RotK, const SEALContext& seal_context, const SecretKey & sk){

//   CKKSEncoder encoder(seal_context);
//   Evaluator evaluator(seal_context,encoder);
//   int slot_count = M1.size();
//   int sq_degree_div_2 = sqrt(slot_count);

//   Ciphertext LT1 = LT(RLWE_ct_1, M1, RotK, seal_context);
//   Ciphertext LT2 = LT(RLWE_ct_2, M2, RotK, seal_context);

//   evaluator.add_inplace(LT1,LT2);

//   return LT1;

// }

// extern Ciphertext Slot_to_coeff_single(const Ciphertext & RLWE_ct_1, const vector<Plaintext> & M1,
// const GaloisKeys & RotK, const SEALContext& seal_context, const SecretKey & sk){

//   CKKSEncoder encoder(seal_context);
//   Evaluator evaluator(seal_context,encoder);
//   int slot_count = M1.size();
//   int sq_degree_div_2 = sqrt(slot_count);

//   Ciphertext LT1 = LT(RLWE_ct_1, M1, RotK, seal_context);
//   //Ciphertext LT2 = LT(RLWE_ct_2, M2, RotK, seal_context);

//   //evaluator.add_inplace(LT1,LT2);

//   return LT1;

// }