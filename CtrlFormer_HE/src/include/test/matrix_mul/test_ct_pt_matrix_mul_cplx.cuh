#include "include.cuh"


void test_ct_pt_matrix_mul_cplx() 
{
    cout << "Starting ct-pt matrix multiplication cplx test..." << endl;
     // parameters setting
    long boundary_K = 25;
    long deg = 59;
    long scale_factor = 2;
    long inverse_deg = 1;

    long logN = 16;
    long loge = 10;

    long logn = 15;
    long sparse_slots = (1 << logn);

    int logp = 46; 
    int logq = 46; 
    int log_special_prime = 60;

    int secret_key_hamming_weight = 192;

    int remaining_level = 5;
    int s2c_level = 3;


    vector<int> coeff_bit_vec;
    coeff_bit_vec.push_back(logq);
    for (int i = 0; i < remaining_level; i++) {
        coeff_bit_vec.push_back(logp);
    }
    for (int i = 0; i < s2c_level; i++) {
        coeff_bit_vec.push_back(logp);
    }
    for (int i = 0; i < FUNCBOOT_LEVEL; i++) {
        coeff_bit_vec.push_back(logq);
    }
    coeff_bit_vec.push_back(log_special_prime);


    EncryptionParameters parms(scheme_type::ckks);

    size_t poly_modulus_degree = (size_t)(1 << logN);
    parms.set_poly_modulus_degree(poly_modulus_degree);
    parms.set_coeff_modulus(CoeffModulus::Create(poly_modulus_degree, coeff_bit_vec));
    parms.set_secret_key_hamming_weight(secret_key_hamming_weight);
    parms.set_sparse_slots(sparse_slots); //fix for EvalPoly 512(ct3)

    PhantomContext context(parms);

    const auto &modulus = context.first_context_data().parms().coeff_modulus();
    double q0 = ((double)modulus[0].value());

    double scale = q0;

    int chain_depth = context.first_context_data().chain_depth() + 1;
    cout << "chain depth: " << chain_depth << endl;

    cout <<"Set encryption parameters and print"<<endl;
    print_parameters(context);

    // instance initialization

    PhantomSecretKey secret_key(context);
    PhantomPublicKey public_key = secret_key.gen_publickey(context);
    PhantomRelinKey relin_keys = secret_key.gen_relinkey(context);
    // PhantomGaloisKey gal_keys = secret_key.create_galois_keys(context);
    PhantomGaloisKey gal_keys;

    Encryptor encryptor(&context, &public_key);
    Decryptor decryptor(&context, &secret_key);
    // CKKSEncoder encoder(context);
    PhantomCKKSEncoder phantom_encoder(context);
    // repack the phantom encoder to SEAL style
    Encoder encoder(&context, &phantom_encoder);
    Evaluator evaluator(&context, &phantom_encoder);
    size_t slot_count = encoder.slot_count();

    cout <<"Slot count: "<<slot_count<<endl;

    auto &context_data = context.key_context_data();
    auto coeff_modulus = context_data.parms().coeff_modulus();
    size_t coeff_modulus_size = coeff_modulus.size();
    double rlwe_ct_modulus = coeff_modulus[0].value();
    //cout <<"q0 = "<<rlwe_ct_modulus<<" log2(q0) = ";
    //cout <<log2(rlwe_ct_modulus)<<endl;

    //updated Sept 5: scale \Delta should be q/p. 
    //double scale = rlwe_ct_modulus;
    cout <<"scale = "<<scale<<" log2(scale) = "<<log2(scale)<<endl;
    //prepare for C2S, S2C and Modraise
    CKKSEvaluator ckks_evaluator(&context, &public_key, &secret_key, &phantom_encoder, &relin_keys, &gal_keys, scale);

    Bootstrapper bootstrapper(
    loge,
    logn,
    logN - 1,
    remaining_level + s2c_level + FUNCBOOT_LEVEL,
    scale,
    boundary_K,
    deg,
    scale_factor,
    inverse_deg,
    &ckks_evaluator);

    cout << "preparing bootstrapping..." << endl;
    bootstrapper.prepare_mod_polynomial();

    cout << "Adding Bootstrapping Keys..." << endl;
    vector<int> gal_steps_vector;
    gal_steps_vector.push_back(0);
    for (int i = 0; i < logN - 1; i++) {
        gal_steps_vector.push_back((1 << i));
    }
    bootstrapper.addLeftRotKeys_Linear_to_vector_3(gal_steps_vector);

    gal_keys = secret_key.create_galois_keys(context);

    std::cout << "Galois key generated from steps vector." << endl;

    bootstrapper.slot_vec.push_back(logn);

    cout << "Generating Linear Transformation Coefficients..." << endl;
    bootstrapper.generate_LT_coefficient_3();

    vector<PhantomCiphertext> enc_self_att_output(768), enc_x_w_self(768);

    // 0. Encryption: input X (128, 768) -> 768 cts level: 9
    {   
        // example input
        vector<vector<double>> single_input_X(768, vector<double>(128, 0.01));

        // input_X: embedded_inputs (128, 768)
        // vector<vector<double>> single_input_X = pnr.transpose(pnr.embedded_inputs);
        // 256 batches
        vector<vector<double>> input_X(768, vector<double>(single_input_X[0].size(), 0.0));
        for (size_t i = 0; i < 768; i++) {
            for (size_t b = 0; b < 1; b++) {
                for (size_t j = 0; j < single_input_X[0].size(); j++) {
                    input_X[i][b * single_input_X[0].size() + j] = single_input_X[i][j];
                }
            }
        }
        PhantomPlaintext plain_X;
        for (size_t i = 0; i < input_X.size(); i++) {
            encoder.encode(input_X[i], scale, plain_X);
            encryptor.encrypt(plain_X, enc_self_att_output[i]);
            evaluator.mod_switch_to_inplace(enc_self_att_output[i], chain_depth - 6); // to level 6
        }
    }
    cout << "Enc_X level: " << context.get_context_data(enc_self_att_output[0].params_id()).chain_depth() << endl;

    vector<vector<complex<double>>> W_self_complex(768, vector<complex<double>>(768, complex<double>(0.2, 0.0)));
    for (size_t i = 0; i < 24; i++) {
        for (size_t j = 0; j < 32; j++){
            for (size_t k = 0; k < 768; k++) {
                if (i % 2 == 1) {
                    // even row: imaginary part
                    W_self_complex[32*i + j][k] = W_self_complex[32*i + j][k] / complex<double>(0.0, 2.0);
                } else {
                    // odd row: real part
                    W_self_complex[32*i + j][k] = W_self_complex[32*i + j][k] / complex<double>(2.0, 0.0);
                }
            }
        }
    }
    


    auto t_XW_self_encoding = 0.0;
    auto t_XW_self = 0.0;
    for (size_t i = 0; i < 768; i++) {
        for (size_t j = 0; j < 768; j++) {
            // encoding process
            auto t_enc_start = chrono::high_resolution_clock::now();
            PhantomPlaintext ecd_W_pos;
            PhantomCiphertext temp_ct;
            // Apply Rd here
            // head-aware
            int head_id = j / 64;
            vector<complex<double>> W_self_rd(slot_count, complex<double>(0.0, 0.0));
            for (size_t k = 0; k < 256; k++){
                for (size_t l = 0; l < 128; l++){
                    size_t idx = k * 128 + l;
                    W_self_rd[idx] = 1.0 * W_self_complex[i][j];
                }
            }

            encoder.encode(W_self_rd, enc_self_att_output[j].params_id(), enc_self_att_output[j].scale(), ecd_W_pos);
            // DEBUG 
            // cout << "[DEBUG] W_self_complex[" << i << "][" << j << "] = " << W_self_complex[i][j] << endl;
            // PhantomPlaintext pt_check;
            // vector<complex<double>> dcd_check;
            // encoder.decode(ecd_W_pos, dcd_check);
            // decryptor.decrypt(enc_self_att_output[j], pt_check);
            // encoder.decode(pt_check, dcd_check);
            // cout << "[DEBUG] enc_self_att_output[" << j << "] = " << dcd_check[0] << endl;
            auto t_enc_end = chrono::high_resolution_clock::now();
            chrono::duration<double> sec_enc = t_enc_end - t_enc_start;
            t_XW_self_encoding += sec_enc.count();

            // computation process
            auto t_start = chrono::high_resolution_clock::now();
            if (j == 0) {
                evaluator.multiply_plain(enc_self_att_output[j], ecd_W_pos, enc_x_w_self[i]);
            } else {
                evaluator.multiply_plain(enc_self_att_output[j], ecd_W_pos, temp_ct);
                evaluator.add_inplace(enc_x_w_self[i], temp_ct);
            }
            // evaluator.multiply_plain(enc_self_att_output[i], ecd_W_pos, temp_ct);
            // evaluator.add_inplace(enc_x_w_self[j], temp_ct);
            auto t_end = chrono::high_resolution_clock::now();
            chrono::duration<double> sec = t_end - t_start;
            t_XW_self += sec.count();
        }
        // rescale process
        auto t_start = chrono::high_resolution_clock::now();
        evaluator.rescale_to_next_inplace(enc_x_w_self[i]);
        enc_x_w_self[i].scale() = scale;
        auto t_end = chrono::high_resolution_clock::now();
        chrono::duration<double> sec = t_end - t_start;
        t_XW_self += sec.count();

        // // add bias
        // PhantomPlaintext ecd_b_pos;
        // auto t_enc_start = chrono::high_resolution_clock::now();
        // encoder.encode(b_self_complex[i][0], enc_x_w_self[i].params_id(), enc_x_w_self[i].scale(), ecd_b_pos);
        // auto t_enc_end = chrono::high_resolution_clock::now();
        // chrono::duration<double> sec_enc = t_enc_end - t_enc_start;
        // t_XW_self_encoding += sec_enc.count();
        // auto t_start2 = chrono::high_resolution_clock::now();
        // evaluator.add_plain_inplace(enc_x_w_self[i], ecd_b_pos);
        // auto t_end2 = chrono::high_resolution_clock::now();
        // chrono::duration<double> sec2 = t_end2 - t_start2;
        // t_XW_self += sec2.count();

        }
        cudaDeviceSynchronize();

        cout << "[DEBUG] Time for X*W_self encoding: " << Bold(t_XW_self_encoding) << Bold("s") << endl;
        cout << "[DEBUG] Time for X*W_self computation: " << Bold(t_XW_self) << Bold("s") << endl;
}