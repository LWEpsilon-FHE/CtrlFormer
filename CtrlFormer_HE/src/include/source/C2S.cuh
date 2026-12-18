#include "include.cuh"

using Complex = complex<double>;
using Matrix = vector<vector<Complex>>;
vector<Complex> matvec_mul(const Matrix& mat, const vector<Complex>& vec) {
    size_t rows = mat.size(), cols = mat[0].size(); vector<Complex> result(rows, Complex(0.0, 0.0));
    for (size_t i = 0; i < rows; ++i)
        for (size_t j = 0; j < cols; ++j)
            result[i] += mat[i][j] * vec[j];
    return result;
}
// Function to conjugate a matrix
Matrix conjugate(const Matrix& mat) {
    Matrix result = mat;
    for (auto& row : result)
        for (auto& val : row)
            val = std::conj(val);
    return result;
}
Matrix transpose(const Matrix& mat) {
    size_t rows = mat.size(), cols = mat[0].size();
    Matrix result(cols, vector<Complex>(rows));
    for (size_t i = 0; i < rows; ++i)
        for (size_t j = 0; j < cols; ++j)
            result[j][i] = mat[i][j];
    return result;
}

Matrix conjugate_transpose(const Matrix& mat) {
    size_t rows = mat.size(), cols = mat[0].size();
    Matrix result(cols, vector<Complex>(rows));
    for (size_t i = 0; i < rows; ++i)
        for (size_t j = 0; j < cols; ++j)
            result[j][i] = conj(mat[i][j]);
    return result;
}
Matrix multiply(const Matrix& A, const Matrix& B) {
    size_t A_rows = A.size(), A_cols = A[0].size();
    size_t B_rows = B.size(), B_cols = B[0].size();

    if (A_cols != B_rows) {
        throw std::runtime_error("Matrix dimensions do not match for multiplication.");
    }

    Matrix result(A_rows, vector<Complex>(B_cols, Complex(0.0, 0.0)));

    for (size_t i = 0; i < A_rows; ++i)
        for (size_t j = 0; j < B_cols; ++j)
            for (size_t k = 0; k < A_cols; ++k)
                result[i][j] += A[i][k] * B[k][j];

    return result;
}
// Function to print a matrix
void print_matrix(const Matrix& mat) {
    for (const auto& row : mat) {
        for (const auto& val : row)
            std::cout << val << "\t";
        std::cout << "\n";
    }
}

//generate 2 N/2 * N/2 matrix
static vector<Matrix> build_idft_matrix(size_t N){
  if (N % 2 != 0) {
        cerr << "N must be even.\n";
    }

  const double PI = acos(-1); // π
    complex<double> psi = std::polar(1.0, PI / N); // 2N-th primitive root of unity

    // Create and fill the matrix
    int rows = N / 2;
    int m = 2 * N;
    vector<vector<complex<double>>> matrix(rows, vector<complex<double>>(N));

    #pragma omp parallel for
    for (int i = 0; i < rows; ++i) {
        long long pow5i = 1;
        for (int k = 0; k < i; ++k) {
            pow5i *= 5; // Compute 5^i
            while (pow5i >= m) {
                pow5i = pow5i - m; 
            }
        }
        //cout << pow5i << endl;
        for (int j = 0; j < N; ++j) {
            long long exponent = pow5i * j;
            matrix[i][j] = pow(psi, exponent);
        }
    }

    // cts_U: up part of U^T
    // cts_D: down part of U^T
    std::vector<std::vector<std::complex<double>>> cts_U(N / 2, std::vector<std::complex<double>>(N / 2));
    std::vector<std::vector<std::complex<double>>> cts_D(N / 2, std::vector<std::complex<double>>(N / 2));

    #pragma omp parallel for
    for (size_t i = 0; i < N / 2; ++i) {
        for (size_t j = 0; j < N / 2; ++j) {
            cts_U[i][j] = matrix[i][j]*(1.0/(double)N);
            cts_D[i][j] = matrix[i][j + N / 2]*(1.0/(double)N);
        }
    }

    vector<vector<complex<double>>>().swap(matrix);

    vector<Matrix> output(4);

    // cts_00, cts_01: for the first output of c-to-s
    output[0] = conjugate_transpose(cts_U);
    output[1] = transpose(cts_U);

    // cts_10, cts_11: for the second output of c-to-s
    output[2] = conjugate_transpose(cts_D);
    output[3] = transpose(cts_D);

  return output;

}



vector<PhantomPlaintext> ecd_ecd_matrix(int degree, double scale, const vector<Matrix>& ecdmatrix, 
   PhantomContext& context, int index, bool switch_flag = false){
  if (index >= 4 || index < 0){
    cout <<"ERROR. ecd matrix copy is not correct. "<<endl;
  }

  vector<PhantomPlaintext> output=ecd_matrix(ecdmatrix[index],context,scale, switch_flag);
  //cout << index<<endl;

  return output;

}

extern vector<PhantomCiphertext> Coeff_to_slot(PhantomCiphertext & RLWE_ct, 
  const vector<PhantomPlaintext> & M1, const vector<PhantomPlaintext> & M2,
  const vector<PhantomPlaintext> & M3, const vector<PhantomPlaintext> & M4,
PhantomGaloisKey & RotK, PhantomContext& context, const PhantomSecretKey & sk){

  PhantomCKKSEncoder phantom_encoder(context);
  Encoder encoder(&context,&phantom_encoder);
  Evaluator evaluator(&context,&phantom_encoder);
  int slot_count = M1.size();
  int sq_degree_div_2 = sqrt(slot_count);

  PhantomCiphertext con_RLWE_ct;
  evaluator.complex_conjugate(RLWE_ct,RotK,con_RLWE_ct);

  vector<PhantomCiphertext> output(2);

  output[0] = LT(RLWE_ct, M1, RotK, context);
  PhantomCiphertext tempLT2 = LT(con_RLWE_ct, M2, RotK, context);
  evaluator.add_inplace(output[0],tempLT2);

  

  output[1] = LT(RLWE_ct, M3, RotK, context);
  PhantomCiphertext tempLT4 = LT(con_RLWE_ct, M4, RotK, context);
  evaluator.add_inplace(output[1],tempLT4);


  return output;

}

extern PhantomCiphertext Coeff_to_slot_single(PhantomCiphertext & RLWE_ct, 
  const vector<PhantomPlaintext> & M1, const vector<PhantomPlaintext> & M2,
PhantomGaloisKey & RotK, PhantomContext& context, const PhantomSecretKey & sk){

  PhantomCKKSEncoder phantom_encoder(context);
  Encoder encoder(&context,&phantom_encoder);
  Evaluator evaluator(&context,&phantom_encoder);
  int slot_count = M1.size();
  int sq_degree_div_2 = sqrt(slot_count);

  PhantomCiphertext con_RLWE_ct;
  evaluator.complex_conjugate(RLWE_ct,RotK,con_RLWE_ct);

  PhantomCiphertext output;

  output = LT(RLWE_ct, M1, RotK, context);
  PhantomCiphertext tempLT2 = LT(con_RLWE_ct, M2, RotK, context);
  evaluator.add_inplace(output,tempLT2);


  return output;

}



// //origin
// using namespace std;
// using namespace seal;

// using Complex = complex<double>;
// using Matrix = vector<vector<Complex>>;
// vector<Complex> matvec_mul(const Matrix& mat, const vector<Complex>& vec) {
//     size_t rows = mat.size(), cols = mat[0].size(); vector<Complex> result(rows, Complex(0.0, 0.0));
//     for (size_t i = 0; i < rows; ++i)
//         for (size_t j = 0; j < cols; ++j)
//             result[i] += mat[i][j] * vec[j];
//     return result;
// }
// // Function to conjugate a matrix
// Matrix conjugate(const Matrix& mat) {
//     Matrix result = mat;
//     for (auto& row : result)
//         for (auto& val : row)
//             val = std::conj(val);
//     return result;
// }
// Matrix transpose(const Matrix& mat) {
//     size_t rows = mat.size(), cols = mat[0].size();
//     Matrix result(cols, vector<Complex>(rows));
//     for (size_t i = 0; i < rows; ++i)
//         for (size_t j = 0; j < cols; ++j)
//             result[j][i] = mat[i][j];
//     return result;
// }

// Matrix conjugate_transpose(const Matrix& mat) {
//     size_t rows = mat.size(), cols = mat[0].size();
//     Matrix result(cols, vector<Complex>(rows));
//     for (size_t i = 0; i < rows; ++i)
//         for (size_t j = 0; j < cols; ++j)
//             result[j][i] = conj(mat[i][j]);
//     return result;
// }
// Matrix multiply(const Matrix& A, const Matrix& B) {
//     size_t A_rows = A.size(), A_cols = A[0].size();
//     size_t B_rows = B.size(), B_cols = B[0].size();

//     if (A_cols != B_rows) {
//         throw std::runtime_error("Matrix dimensions do not match for multiplication.");
//     }

//     Matrix result(A_rows, vector<Complex>(B_cols, Complex(0.0, 0.0)));

//     for (size_t i = 0; i < A_rows; ++i)
//         for (size_t j = 0; j < B_cols; ++j)
//             for (size_t k = 0; k < A_cols; ++k)
//                 result[i][j] += A[i][k] * B[k][j];

//     return result;
// }
// // Function to print a matrix
// void print_matrix(const Matrix& mat) {
//     for (const auto& row : mat) {
//         for (const auto& val : row)
//             std::cout << val << "\t";
//         std::cout << "\n";
//     }
// }

// //generate 2 N/2 * N/2 matrix
// static vector<Matrix> build_idft_matrix(size_t N){
//   if (N % 2 != 0) {
//         cerr << "N must be even.\n";
//     }

//   const double PI = acos(-1); // π
//     complex<double> psi = polar(1.0, PI / N); // 2N-th primitive root of unity

//     // Create and fill the matrix
//     int rows = N / 2;
//     int m = 2 * N;
//     vector<vector<complex<double>>> matrix(rows, vector<complex<double>>(N));

//     for (int i = 0; i < rows; ++i) {
//         long long pow5i = 1;
//         for (int k = 0; k < i; ++k) {
//             pow5i *= 5; // Compute 5^i
//             while (pow5i >= m) {
//                 pow5i = pow5i - m; 
//             }
//         }
//         //cout << pow5i << endl;
//         for (int j = 0; j < N; ++j) {
//             long long exponent = pow5i * j;
//             matrix[i][j] = pow(psi, exponent);
//         }
//     }

//     // cts_U: up part of U^T
//     // cts_D: down part of U^T
//     std::vector<std::vector<std::complex<double>>> cts_U(N / 2, std::vector<std::complex<double>>(N / 2));
//     std::vector<std::vector<std::complex<double>>> cts_D(N / 2, std::vector<std::complex<double>>(N / 2));

//     for (size_t i = 0; i < N / 2; ++i) {
//         for (size_t j = 0; j < N / 2; ++j) {
//             cts_U[i][j] = matrix[i][j]*(1.0/(double)N);
//             cts_D[i][j] = matrix[i][j + N / 2]*(1.0/(double)N);
//         }
//     }

//     vector<vector<complex<double>>>().swap(matrix);

//     vector<Matrix> output(4);

//     // cts_00, cts_01: for the first output of c-to-s
//     output[0] = conjugate_transpose(cts_U);
//     output[1] = transpose(cts_U);

//     // cts_10, cts_11: for the second output of c-to-s
//     output[2] = conjugate_transpose(cts_D);
//     output[3] = transpose(cts_D);

//   return output;

// }



// vector<Plaintext> ecd_ecd_matrix(int degree, double scale, const vector<Matrix>& ecdmatrix, 
//   const SEALContext& seal_context, int index){
//   if (index >= 4 || index < 0){
//     cout <<"ERROR. ecd matrix copy is not correct. "<<endl;
//   }

//   vector<Plaintext> output=ecd_matrix(ecdmatrix[index],seal_context,scale);
//   //cout << index<<endl;

//   return output;

// }

// extern vector<Ciphertext> Coeff_to_slot(const Ciphertext & RLWE_ct, 
//   const vector<Plaintext> & M1, const vector<Plaintext> & M2,
//   const vector<Plaintext> & M3, const vector<Plaintext> & M4,
// const GaloisKeys & RotK, const SEALContext& seal_context, const SecretKey & sk){

//   CKKSEncoder encoder(seal_context);
//   Evaluator evaluator(seal_context,encoder);
//   int slot_count = M1.size();
//   int sq_degree_div_2 = sqrt(slot_count);

//   Ciphertext con_RLWE_ct;
//   evaluator.complex_conjugate(RLWE_ct,RotK,con_RLWE_ct);

//   vector<Ciphertext> output(2);

//   output[0] = LT(RLWE_ct, M1, RotK, seal_context);
//   Ciphertext tempLT2 = LT(con_RLWE_ct, M2, RotK, seal_context);
//   evaluator.add_inplace(output[0],tempLT2);

  

//   output[1] = LT(RLWE_ct, M3, RotK, seal_context);
//   Ciphertext tempLT4 = LT(con_RLWE_ct, M4, RotK, seal_context);
//   evaluator.add_inplace(output[1],tempLT4);


//   return output;

// }

// extern Ciphertext Coeff_to_slot_single(const Ciphertext & RLWE_ct, 
//   const vector<Plaintext> & M1, const vector<Plaintext> & M2,
// const GaloisKeys & RotK, const SEALContext& seal_context, const SecretKey & sk){

//   CKKSEncoder encoder(seal_context);
//   Evaluator evaluator(seal_context,encoder);
//   int slot_count = M1.size();
//   int sq_degree_div_2 = sqrt(slot_count);

//   Ciphertext con_RLWE_ct;
//   evaluator.complex_conjugate(RLWE_ct,RotK,con_RLWE_ct);

//   Ciphertext output;

//   output = LT(RLWE_ct, M1, RotK, seal_context);
//   Ciphertext tempLT2 = LT(con_RLWE_ct, M2, RotK, seal_context);
//   evaluator.add_inplace(output,tempLT2);


//   return output;

// }