#include "include.cuh"


vector<PhantomCiphertext> CtrlFormer_Layer_Forward(
    PhantomContext &context,
    vector<PhantomCiphertext> &enc_X,
    PhantomRelinKey &relin_keys,
    PhantomGaloisKey &gal_keys,
    Bootstrapper &bootstrapper,
    PhantomPublicKey &public_key,
    PhantomSecretKey &secret_key,
    const vector<complex<double>> &exp_coeff,
    const vector<complex<double>> &lut_coeff_softmax,
    const vector<complex<double>> &lut_coeff_gelu,
    string layer_index,
    bool is_debug = false
)
{
    // load data
    string fd = "layer_" + layer_index;
    PnR pnr("bert_base");
    cout << "Loading all data and preprocessing for PnR..." << endl;
    cout << "===============================" << endl;
    pnr.load_all_data(fd);
    cout << "All data loaded and preprocessed." << endl;
    cout << "===============================" << endl;
    cout << endl;

    // initialize
    PhantomCKKSEncoder phantom_encoder(context);
    Encoder encoder(&context, &phantom_encoder);
    Evaluator evaluator(&context, &phantom_encoder);

    Encryptor encryptor(&context, &public_key);
    Decryptor decryptor(&context, &secret_key);

    size_t poly_modulus_degree = context.first_context_data().parms().poly_modulus_degree();
    size_t slot_count = encoder.slot_count();

    const auto &modulus = context.first_context_data().parms().coeff_modulus();
    double q0 = ((double)modulus[0].value());

    double scale = enc_X[0].scale();
    cout << "Initial scale: " << scale << endl;
    int chain_depth = context.first_context_data().chain_depth() + 1;

    // unused
    vector<complex<double>> batch_mask(slot_count, 1.0 + 0.0i);
    // for (size_t s = 0; s < pnr.seq_len; s++) {
    //     batch_mask[s] = 1.0 + 0.0i;
    // }

    vector<PhantomCiphertext> enc_self_att_output(768);
    {
        cout << "[STEP 1] Q, K, V" << endl;

        vector<vector<PhantomCiphertext>> enc_Q(12, vector<PhantomCiphertext>(32));
        vector<vector<PhantomCiphertext>> enc_K(12, vector<PhantomCiphertext>(32));
        vector<vector<PhantomCiphertext>> enc_V(12, vector<PhantomCiphertext>(32));
        
        // initialize with 0
        {
            PhantomCiphertext zero_ct;
            PhantomPlaintext plain_zero;
            encoder.encode(0.0, enc_X[0].scale(), plain_zero);
            encryptor.encrypt(plain_zero, zero_ct);

            evaluator.mod_switch_to_inplace(zero_ct, chain_depth - 9); 

            for (size_t i = 0; i < 12; i++) {
                for (size_t j = 0; j < 32; j++) {
                enc_V[i][j] = deep_copy_cipher(zero_ct, context);
                }
            }

            evaluator.mod_switch_to_inplace(zero_ct, chain_depth - 6); 

            for (size_t i = 0; i < 12; i++) {
                for (size_t j = 0; j < 32; j++) {
                enc_Q[i][j] = deep_copy_cipher(zero_ct, context);
                enc_K[i][j] = deep_copy_cipher(zero_ct, context);
                }
            }
        }

        {   
            vector<vector<complex<double>>> WQ_complex = pnr.transpose(pnr.query_weight_cplx);
            vector<vector<complex<double>>> WK_complex = pnr.transpose(pnr.key_weight_cplx);
            vector<vector<complex<double>>> WV_complex = pnr.transpose(pnr.value_weight_cplx);

            vector<vector<complex<double>>> bQ_complex = pnr.transpose(pnr.query_bias_cplx);
            vector<vector<complex<double>>> bK_complex = pnr.transpose(pnr.key_bias_cplx);
            vector<vector<complex<double>>> bV_complex = pnr.transpose(pnr.value_bias_cplx);
            
            auto att_mask_for_v = pnr.att_mask_for_v; // (bsz:256, seqlen:128)
            // V
            for (size_t i = 0; i < WV_complex.size(); i++) {
                int h_ind = i / (pnr.head_size / 2);
                int l_ind = i % (pnr.head_size / 2);
                for (size_t j = 0; j < WV_complex[0].size(); j++) {
                    // encoding process
                    PhantomPlaintext ecd_W_pos;
                    PhantomCiphertext temp_ct;
                    vector<complex<double>> WV_complex_apply_mask(32768, 0.0 + 0.0i);
                    for (size_t b = 0; b < 32768; b++) {
                        WV_complex_apply_mask[b] = WV_complex[i][j] * att_mask_for_v[b];
                    }
                    encoder.encode(WV_complex_apply_mask, enc_X[j].params_id(), enc_X[j].scale(), ecd_W_pos);

                    // computation process
                    auto t_start = chrono::high_resolution_clock::now();
                    evaluator.multiply_plain(enc_X[j], ecd_W_pos, temp_ct);
                    evaluator.add_inplace(enc_V[h_ind][l_ind], temp_ct);
                    auto t_end = chrono::high_resolution_clock::now();
                    chrono::duration<double> sec = t_end - t_start;
                }
                // rescale process
                evaluator.rescale_to_next_inplace(enc_V[h_ind][l_ind]);
                enc_V[h_ind][l_ind].scale() = scale;

                // add bias
                PhantomPlaintext ecd_bV;
                // apply attn mask to bias as well
                vector<complex<double>> bV_complex_apply_mask(32768, 0.0 + 0.0i);
                for (size_t b = 0; b < 32768; b++) {
                    bV_complex_apply_mask[b] = bV_complex[i][0] * att_mask_for_v[b];
                }
                encoder.encode(bV_complex_apply_mask, enc_V[h_ind][l_ind].params_id(), enc_V[h_ind][l_ind].scale(), ecd_bV);
                evaluator.add_plain_inplace(enc_V[h_ind][l_ind], ecd_bV);
            }

            // enc_X mod_switch for Q, K computation
            for (size_t k = 0; k < enc_X.size(); k++) {
                evaluator.mod_switch_to_inplace(enc_X[k], chain_depth - 6); 
            }


            // Q
            for (size_t i = 0; i < WQ_complex.size(); i++) {
                int h_ind = i / (pnr.head_size / 2);
                int l_ind = i % (pnr.head_size / 2);
                for (size_t j = 0; j < WQ_complex[0].size(); j++) {
                        // encoding process
                        PhantomPlaintext ecd_W_pos;
                        PhantomCiphertext temp_ct;
                        vector<complex<double>> WQ_complex_apply_mask(32768, 0.0 + 0.0i);
                        for (size_t b = 0; b < 32768; b++) {
                            WQ_complex_apply_mask[b] = WQ_complex[i][j] * batch_mask[b];
                        }
                        encoder.encode(WQ_complex_apply_mask, enc_X[j].params_id(), enc_X[j].scale(), ecd_W_pos);
                        // computation process
                        evaluator.multiply_plain(enc_X[j], ecd_W_pos, temp_ct);
                        evaluator.add_inplace(enc_Q[h_ind][l_ind], temp_ct);
                }
                // rescale process
                evaluator.rescale_to_next_inplace(enc_Q[h_ind][l_ind]);
                enc_Q[h_ind][l_ind].scale() = scale;

                // add bias
                PhantomPlaintext ecd_bQ;


                vector<complex<double>> bQ_complex_apply_mask(32768, 0.0 + 0.0i);
                for (size_t b = 0; b < 32768; b++) {
                    bQ_complex_apply_mask[b] = bQ_complex[i][0] * batch_mask[b];
                }
                encoder.encode(bQ_complex_apply_mask, enc_Q[h_ind][l_ind].params_id(), enc_Q[h_ind][l_ind].scale(), ecd_bQ);
                evaluator.add_plain_inplace(enc_Q[h_ind][l_ind], ecd_bQ);
            }
            // K
            for (size_t i = 0; i < WK_complex.size(); i++) {
                int h_ind = i / (pnr.head_size / 2);
                int l_ind = i % (pnr.head_size / 2);
                for (size_t j = 0; j < WK_complex[0].size(); j++) {
                    // encoding process
                    PhantomPlaintext ecd_W_pos;
                    PhantomCiphertext temp_ct;
                    vector<complex<double>> WK_complex_apply_mask(32768, 0.0 + 0.0i);
                    for (size_t b = 0; b < 32768; b++) {
                        WK_complex_apply_mask[b] = WK_complex[i][j] * batch_mask[b];
                    }

                    encoder.encode(WK_complex_apply_mask, enc_X[j].params_id(), enc_X[j].scale(), ecd_W_pos);

                    // computation process
                    evaluator.multiply_plain(enc_X[j], ecd_W_pos, temp_ct);
                    evaluator.add_inplace(enc_K[h_ind][l_ind], temp_ct);
                }
                // rescale process
                evaluator.rescale_to_next_inplace(enc_K[h_ind][l_ind]);
                enc_K[h_ind][l_ind].scale() = scale;

                // add bias
                PhantomPlaintext ecd_bK;
                // apply batch mask to bias as well
                vector<complex<double>> bK_complex_apply_mask(32768, 0.0 + 0.0i);
                for (size_t b = 0; b < 32768; b++) {
                    bK_complex_apply_mask[b] = bK_complex[i][0] * batch_mask[b];
                }
                encoder.encode(bK_complex_apply_mask, enc_K[h_ind][l_ind].params_id(), enc_K[h_ind][l_ind].scale(), ecd_bK);
                evaluator.add_plain_inplace(enc_K[h_ind][l_ind], ecd_bK);
            }
        }

        cout << "Q, K, V computation done. Mul level consumed: 1" << endl;
        cout << endl;

        cout << "[STEP 2] QK^T" << endl;
        vector<vector<PhantomCiphertext>> enc_QK(12, vector<PhantomCiphertext>(128));
        {
            auto t_start = chrono::high_resolution_clock::now();
            for (size_t i = 0; i < 12; i++) {
                enc_QK[i] = ct_ct_split_matrix_mul_colpacking(
                    enc_Q[i], 
                    enc_K[i], 
                    gal_keys,
                    relin_keys,
                    context,
                    /*col_X*/32,
                    /*row_X*/128,
                    /*col_W*/32,
                    /*row_W*/128,
                    /*num_batch*/pnr.batch_size);
            }
        }
        cout << "QK^T computation done. Mul level consumed: 1" << endl;
        cout << endl;

        cout << "[STEP 3] Functional Bootstrapping: XControl" << endl;
        vector<vector<PhantomCiphertext>> enc_softmax_result(12, vector<PhantomCiphertext>(128));

        {
            for(size_t i = 0; i < 12; i++){
                for(size_t j = 0; j < 128; j++){
                    enc_softmax_result[i][j] = FuncBoot_slot_v2_out1(enc_QK[i][j], lut_coeff_softmax, exp_coeff, relin_keys, bootstrapper, 
            poly_modulus_degree, slot_count, context, secret_key);

                    // conjecture to eliminate imaginary part
                    PhantomCiphertext temp_ct;
                    evaluator.complex_conjugate(enc_softmax_result[i][j], gal_keys, temp_ct);
                    evaluator.add_inplace_reduced_error(enc_softmax_result[i][j], temp_ct);
                }
            }
        }

        

        cout << "[STEP 4] SoftmaxV" << endl;
        vector<vector<PhantomCiphertext>> enc_softmaxV(12, vector<PhantomCiphertext>(64));
        {
        
            for (size_t i = 0; i < 12; i++) {
                vector<PhantomCiphertext> acc = ct_ct_split_matrix_mul_diagpacking(enc_softmax_result[i], enc_V[i], gal_keys, relin_keys, context, /*col_X*/128, /*row_X*/128, /*col_W*/32, /*row_W*/128, /*num_batch*/pnr.batch_size);
                for (size_t j = 0; j < 64; j++) {
                    enc_softmaxV[i][j] = deep_copy_cipher(acc[j], context);
                }
            }
        }

        cout << "SoftmaxV computation done. Mul level consumed: 1" << endl;
        cout << endl;

        // check mem usage
        // all intermediate results:
        /*
        enc_X, enc_Q, enc_K, enc_V, enc_QK, enc_QK_rot_merged,
        enc_softmax_result, enc_softmax_rot_divided
        */
        cudaDeviceSynchronize();


        cout << "[STEP 7] Put cts together" << endl;
        vector<PhantomCiphertext> enc_result(768);
        {
            for (size_t i = 0; i < 12; i++) {
                for (size_t j = 0; j < 64; j++) {
                    enc_self_att_output[i * 64 + j] = deep_copy_cipher(enc_softmaxV[i][j], context);
                }
            }
            cout << "Put cts together done." << endl;
            cout << endl;
        }

    }

    cudaDeviceSynchronize();
    cudaMemPool_t pool;
    cudaDeviceGetDefaultMemPool(&pool, 0);
    cudaMemPoolTrimTo(pool, 0);


    // new start
    vector<PhantomCiphertext> enc_x_w_final(768);
    {
        cout << "[STEP 5] X*W_self" << endl;
        vector<PhantomCiphertext> enc_x_w_self(768);

        // complex number version
        {

            vector<vector<complex<double>>> W_self_complex = pnr.transpose(pnr.self_output_dense_weight_cplx);
            vector<vector<complex<double>>> b_self_complex = pnr.transpose(pnr.self_output_dense_bias_cplx);


            for (size_t i = 0; i < 768; i++) {
                for (size_t j = 0; j < 768; j++) {
                    // encoding process
                    PhantomPlaintext ecd_W_pos;
                    PhantomCiphertext temp_ct;
                    // Apply Rd here
                    // head-aware
                    int head_id = j / pnr.head_size;
                    vector<complex<double>> W_self_rd(slot_count, complex<double>(0.0, 0.0));
                    //[256 | 256 | .. | 256] layout
                    for (size_t b = 0; b < pnr.batch_size; b++){
                        for (size_t l = 0; l < pnr.seq_len; l++){
                            W_self_rd[b + l * pnr.batch_size] = pnr.running_denominator[head_id][l] * W_self_complex[i][j];
                        }
                    }

                    encoder.encode(W_self_rd, enc_self_att_output[j].params_id(), enc_self_att_output[j].scale(), ecd_W_pos);
                    // computation process
                    if (j == 0) {
                        evaluator.multiply_plain(enc_self_att_output[j], ecd_W_pos, enc_x_w_self[i]);
                    } else {
                        evaluator.multiply_plain(enc_self_att_output[j], ecd_W_pos, temp_ct);
                        evaluator.add_inplace(enc_x_w_self[i], temp_ct);
                    }
                }
                // rescale process
                evaluator.rescale_to_next_inplace(enc_x_w_self[i]);
                enc_x_w_self[i].scale() = scale;

                // add bias
                PhantomPlaintext ecd_b_pos;
                // apply batch mask to bias as well
                vector<complex<double>> b_self_complex_apply_mask(32768, 0.0 + 0.0i);
                for (size_t b = 0; b < 32768; b++) {
                    b_self_complex_apply_mask[b] = b_self_complex[i][0] * batch_mask[b];
                }
                encoder.encode(b_self_complex_apply_mask, enc_x_w_self[i].params_id(), enc_x_w_self[i].scale(), ecd_b_pos);
                evaluator.add_plain_inplace(enc_x_w_self[i], ecd_b_pos);

            }
            cudaDeviceSynchronize();

        }

        // add residual connection
        {
            for (size_t i = 0; i < enc_x_w_self.size(); i++) {
                while (enc_X[i].params_id() != enc_x_w_self[i].params_id()) {
                    evaluator.mod_switch_to_next_inplace(enc_X[i]);
                }
                evaluator.add_inplace(enc_x_w_self[i], enc_X[i]);
            }
        }

        cout << "X*W_self computation done. Mul level consumed: 1" << endl;
        cout << endl;

        cout << "[STEP 6] LayerNorm" << endl;
        vector<PhantomCiphertext> enc_layernorm_output(768);
        {
            auto self_output_W_ln = pnr.self_output_LayerNorm_weight;
            auto self_output_b_ln = pnr.self_output_LayerNorm_bias;

            vector<PhantomPlaintext> ecdln(768), ecdln_div_dim(768);
            for (size_t i = 0; i < 768; i++) {
                // apply batch mask to gamma as well
                vector<complex<double>> g_ln_complex_apply_mask(32768, 0.0 + 0.0i);
                vector<complex<double>> divln_complex_apply_mask(32768, 0.0 + 0.0i);
                for (size_t b = 0; b < 32768; b++) {
                    g_ln_complex_apply_mask[b] = self_output_W_ln[i][0] * batch_mask[b];
                    divln_complex_apply_mask[b] = (self_output_W_ln[i][0] / 768.0) * batch_mask[b];
                }
                encoder.encode(g_ln_complex_apply_mask, enc_x_w_self[i].params_id(), enc_x_w_self[i].scale(), ecdln[i]);
                encoder.encode(divln_complex_apply_mask, enc_x_w_self[i].params_id(), enc_x_w_self[i].scale(), ecdln_div_dim[i]);
                // encoder.encode(self_output_b_ln[i][0], enc_x_w_self[i].params_id(), enc_x_w_self[i].scale(), bias_mat[i]);
            }
            PhantomCiphertext ave_x = deep_copy_cipher(enc_x_w_self[0], context);
            
            // compute sum=(x0+x1+...+x768)
            for (size_t i = 1; i < 768; i++) {
                evaluator.add_inplace(ave_x, enc_x_w_self[i]);
            }
            // compute x*gamma - sum*(gamma/dim) + bias
            for (size_t i = 0; i < 768; i++) {
                PhantomCiphertext ave_x_div;
                evaluator.multiply_plain(ave_x, ecdln_div_dim[i], ave_x_div);
                evaluator.rescale_to_next_inplace(ave_x_div);


                enc_layernorm_output[i] = deep_copy_cipher(enc_x_w_self[i], context);
                evaluator.multiply_plain_inplace(enc_layernorm_output[i], ecdln[i]);
                evaluator.rescale_to_next_inplace(enc_layernorm_output[i]);

                evaluator.sub_inplace(enc_layernorm_output[i], ave_x_div);

                PhantomPlaintext ecd_bias;
                // apply batch mask to bias as well
                vector<complex<double>> b_ln_complex_apply_mask(32768, 0.0 + 0.0i);
                for (size_t b = 0; b < 32768; b++) {
                    b_ln_complex_apply_mask[b] = self_output_b_ln[i][0] * batch_mask[b];
                }
                encoder.encode(b_ln_complex_apply_mask, enc_layernorm_output[i].params_id(), enc_layernorm_output[i].scale(), ecd_bias);
                evaluator.add_plain_inplace(enc_layernorm_output[i], ecd_bias);
            }
        }

        cout << "LayerNorm computation done. Mul level consumed: 1" << endl;
        cout << endl;



        cout << "[STEP 7] X*W_inter" << endl;
        vector<PhantomCiphertext> enc_x_w_inter(3072);

        { 
            // complex number version
            vector<vector<complex<double>>> W_inter_complex = pnr.transpose(pnr.intermediate_dense_weight_cplx);
            vector<vector<complex<double>>> b_inter_complex = pnr.transpose(pnr.intermediate_dense_bias_cplx);

            // accelerated version
            for (size_t i = 0; i < 1536; i++) {
                for (size_t j = 0; j < 768; j++) {
                    // encoding process
                    PhantomPlaintext ecd_W_pos;
                    PhantomCiphertext temp_ct;
                    // apply batch mask here
                    vector<complex<double>> W_inter_apply_mask(slot_count, complex<double>(0.0, 0.0));
                    for (size_t b = 0; b < slot_count; b++) {
                        W_inter_apply_mask[b] = W_inter_complex[i][j] * batch_mask[b];
                    }
                    encoder.encode(W_inter_apply_mask, enc_layernorm_output[j].params_id(), enc_layernorm_output[j].scale(), ecd_W_pos);


                    // computation process
                    if (j == 0) {
                        evaluator.multiply_plain(enc_layernorm_output[j], ecd_W_pos, enc_x_w_inter[i]);
                    } else {
                        evaluator.multiply_plain(enc_layernorm_output[j], ecd_W_pos, temp_ct);
                        evaluator.add_inplace(enc_x_w_inter[i], temp_ct);
                    }
                }
                // rescale process
                evaluator.rescale_to_next_inplace(enc_x_w_inter[i]);
                enc_x_w_inter[i].scale() = scale;

                // add bias
                PhantomPlaintext ecd_b_pos;
                // apply batch mask to bias as well
                vector<complex<double>> b_inter_complex_apply_mask(32768, 0.0 + 0.0i);
                for (size_t b = 0; b < 32768; b++) {
                    b_inter_complex_apply_mask[b] = b_inter_complex[i][0] * batch_mask[b];
                }

                encoder.encode(b_inter_complex_apply_mask, enc_x_w_inter[i].params_id(), enc_x_w_inter[i].scale(), ecd_b_pos);
                evaluator.add_plain_inplace(enc_x_w_inter[i], ecd_b_pos);
            }
            cudaDeviceSynchronize();
        }


        cout << "X*W_inter computation done. Mul level consumed: 1" << endl;
        cout << endl;


        // 12. Functional Bootstrapping: GELU 
        cout << "[STEP 8] Functional Bootstrapping: GELU" << endl;
        vector<PhantomCiphertext> enc_gelu_result(3072);

        {
            for(size_t i = 0; i < 1536; i++) {
                vector<PhantomCiphertext> ct_output = FuncBoot_slot_v2_2ct(enc_x_w_inter[i], lut_coeff_gelu, exp_coeff, relin_keys, bootstrapper, 
            poly_modulus_degree, slot_count, context, secret_key);
                enc_gelu_result[i] = deep_copy_cipher(ct_output[0], context);
                enc_gelu_result[1536+i] = deep_copy_cipher(ct_output[1], context);
            }
        }

        cout << "GELU computation done." << endl;
        cout << endl;

        {
            for(size_t i = 0; i < enc_gelu_result.size(); i++) {
                evaluator.mod_switch_to_inplace(enc_gelu_result[i], chain_depth - 3);
            }
        }

        cout << "[STEP 9] X*W_final" << endl;

        {   

            auto W_final = pnr.final_output_dense_weight;
            auto b_final = pnr.final_output_dense_bias;

            // accelerated complex version
            for (size_t i = 0; i < 768; i++) {
                for (size_t j = 0; j < 3072; j++) {
                    // encoding process
                    PhantomPlaintext ecd_W_pos;
                    PhantomCiphertext temp_ct;
                    // apply batch mask here
                    vector<complex<double>> W_final_apply_mask(slot_count, complex<double>(0.0, 0.0));
                    for (size_t b = 0; b < slot_count; b++) {
                        W_final_apply_mask[b] = W_final[i][j] * batch_mask[b];
                    }
                    encoder.encode(W_final_apply_mask, enc_gelu_result[j].params_id(), enc_gelu_result[j].scale(), ecd_W_pos);

                    // computation process
                    if (j == 0) {
                        evaluator.multiply_plain(enc_gelu_result[j], ecd_W_pos, enc_x_w_final[i]);
                    } else {
                        evaluator.multiply_plain(enc_gelu_result[j], ecd_W_pos, temp_ct);
                        evaluator.add_inplace(enc_x_w_final[i], temp_ct);
                    }
                }
                // rescale process
                evaluator.rescale_to_next_inplace(enc_x_w_final[i]);
                enc_x_w_final[i].scale() = scale;

                // add bias
                PhantomPlaintext ecd_b_pos;
                // apply batch mask to bias as well
                vector<complex<double>> b_final_complex_apply_mask(32768, 0.0 + 0.0i);
                for (size_t b = 0; b < 32768; b++) {
                    b_final_complex_apply_mask[b] = b_final[i][0] * batch_mask[b];
                }
                encoder.encode(b_final_complex_apply_mask, enc_x_w_final[i].params_id(), enc_x_w_final[i].scale(), ecd_b_pos);
                evaluator.add_plain_inplace(enc_x_w_final[i], ecd_b_pos);
            }
            cudaDeviceSynchronize();
        }



        // add residual connection, layernorm output lvl > X*W_final
        {
            for(size_t i = 0; i < enc_layernorm_output.size(); i++) {
                while (enc_layernorm_output[i].params_id() != enc_x_w_final[i].params_id()) {
                    evaluator.mod_switch_to_next_inplace(enc_layernorm_output[i]);
                }
                evaluator.add_inplace(enc_x_w_final[i], enc_layernorm_output[i]);
            }
        }
        cudaDeviceSynchronize();

        cout << "X*W_final computation done. Mul level consumed: 1" << endl;
        cout << endl;

        // check mem usage
        /*enc_x_w_self, enc_layernorm_output, enc_x_w_inter, enc_gelu_result*/
        cudaDeviceSynchronize();

    }

    cudaDeviceSynchronize();
    cudaDeviceGetDefaultMemPool(&pool, 0);
    cudaMemPoolTrimTo(pool, 0);


    cout << "[STEP 10] LayerNorm" << endl;
    vector<PhantomCiphertext> enc_final_layernorm_output(768);
    {   

        auto final_output_W_ln = pnr.final_output_LayerNorm_weight;
        auto final_output_b_ln = pnr.final_output_LayerNorm_bias;
        vector<PhantomPlaintext> ecdln(768), ecdln_div_dim(768);
        for (size_t i = 0; i < 768; i++) {
            // apply batch mask to gamma as well
            vector<complex<double>> g_ln_complex_apply_mask(32768, 0.0 + 0.0i);
            vector<complex<double>> divln_complex_apply_mask(32768, 0.0 + 0.0i);
            for (size_t b = 0; b < 32768; b++) {
                g_ln_complex_apply_mask[b] = final_output_W_ln[i][0] * batch_mask[b];
                divln_complex_apply_mask[b] = (final_output_W_ln[i][0] / 768.0) * batch_mask[b];
            }
            encoder.encode(g_ln_complex_apply_mask, enc_x_w_final[i].params_id(), enc_x_w_final[i].scale(), ecdln[i]);
            encoder.encode(divln_complex_apply_mask, enc_x_w_final[i].params_id(), enc_x_w_final[i].scale(), ecdln_div_dim[i]);
            // encoder.encode(final_output_b_ln[i][0], enc_x_w_final[i].params_id(), enc_x_w_final[i].scale(), bias_mat[i]);
        }
        PhantomCiphertext ave_x = deep_copy_cipher(enc_x_w_final[0], context);

        // compute u=(x0+x1+...+x768)
        for (size_t i = 1; i < 768; i++) {
            evaluator.add_inplace(ave_x, enc_x_w_final[i]);
        }

        // compute (x-u)*ln
        for (size_t i = 0; i < 768; i++) {
            PhantomCiphertext ave_x_div;
            evaluator.multiply_plain(ave_x, ecdln_div_dim[i], ave_x_div);
            evaluator.rescale_to_next_inplace(ave_x_div);

            enc_final_layernorm_output[i] = deep_copy_cipher(enc_x_w_final[i], context);
            evaluator.multiply_plain_inplace(enc_final_layernorm_output[i], ecdln[i]);
            evaluator.rescale_to_next_inplace(enc_final_layernorm_output[i]);
            evaluator.sub_inplace(enc_final_layernorm_output[i], ave_x_div);
            PhantomPlaintext ecd_bias;
            // apply batch mask to bias as well
            vector<complex<double>> b_ln_complex_apply_mask(32768, 0.0 + 0.0i);
            for (size_t b = 0; b < 32768; b++) {
                b_ln_complex_apply_mask[b] = final_output_b_ln[i][0] * batch_mask[b];
            }
            encoder.encode(b_ln_complex_apply_mask, enc_final_layernorm_output[i].params_id(), enc_final_layernorm_output[i].scale(), ecd_bias);
            evaluator.add_plain_inplace(enc_final_layernorm_output[i], ecd_bias);
        }
    }

    cout << "LayerNorm computation done. Mul level consumed: 1" << endl;
    cout << endl;


    return enc_final_layernorm_output;
}