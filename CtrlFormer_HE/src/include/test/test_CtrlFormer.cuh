#include "include.cuh"


void test_CtrlFormer()
{
    cout << "This is the single thread test for CtrlFormer." << endl;

    // parameters setting
    long boundary_K = 25;
    long deg = 59;
    long scale_factor = 2;
    long inverse_deg = 1;

    long logN = 16;
    long loge = 10;

    long logn = 15;
    long sparse_slots = (1 << logn);

    int logp = 51; 
    int logq = 51; 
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

    cout <<"Set encryption parameters and print"<<endl;
    print_parameters(context);

    // instance initialization

    PhantomSecretKey secret_key(context);
    PhantomPublicKey public_key = secret_key.gen_publickey(context);
    PhantomRelinKey relin_keys = secret_key.gen_relinkey(context);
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

    //read coeff from txt file
    vector<complex<double>> exp_coeff(coeff25);

    vector<complex<double>> lut_coeff_gelu(512,0), lut_coeff_softmax(512,0);

    ifstream infile;

    infile.open("12layers_gelu_74.txt");
    if(!infile.is_open()){
        cout <<"cannot open file 12layers_gelu_74.txt. "<<endl;
    }
    for (int i = 0; i < 512; ++i){
        double real, imag;
        infile >> real;
        infile >> imag;
        lut_coeff_gelu[i].real(real);
        lut_coeff_gelu[i].imag(imag);
    }
    infile.close();

    infile.open("12layers_xcontrol_164.txt");
    if(!infile.is_open()){
        cout <<"cannot open file 12layers_xcontrol_164.txt. "<<endl;
    }
    for (int i = 0; i < 512; ++i){
        double real, imag;
        infile >> real;
        infile >> imag;
        lut_coeff_softmax[i].real(real);
        lut_coeff_softmax[i].imag(imag);
    }
    infile.close();

    PnR pnr("bert_base");
    checkpoints cp = pnr.load_checkpoint("./checkpoints");




    {   
        vector<PhantomCiphertext> enc_X(768);
        // 0. Encryption: input X (128, 768) -> 768 cts 

        // input_X: embedded_inputs (128, 768)
        vector<vector<double>> single_input_X = pnr.transpose(cp.hidden_states); // (768, 128)
        // 256 batches
        vector<vector<double>> input_X(768, vector<double>(single_input_X[0].size() * pnr.batch_size, 0.0));
        for (size_t i = 0; i < 768; i++) {
            for (size_t j = 0; j < single_input_X[0].size(); j++) {
                for (size_t b = 0; b < pnr.batch_size; b++) {
                    input_X[i][j * pnr.batch_size + b] = single_input_X[i][j]; // [256 | 256 | 256 ...]
                }
            }
        }
        PhantomPlaintext plain_X;
        for (size_t i = 0; i < input_X.size(); i++) {
            encoder.encode(input_X[i], scale, plain_X);
            encryptor.encrypt(plain_X, enc_X[i]);
            evaluator.mod_switch_to_inplace(enc_X[i], chain_depth - 9); 
            
        }
        cout << "enc_X scale: " << enc_X[0].scale() << endl;

        // start!
        for (int layer_idx = cp.layer_idx + 1; layer_idx < 1; layer_idx++) {
            if (layer_idx == 0){
                cout << "This is a new start from layer 0." << endl;
            } else {
                cout << "Continue from checkpoint at layer " << layer_idx << "." << endl;
            }
            cout << "==============================" << endl;
            cout << "CtrlFormer Layer " << layer_idx << " forward..." << endl;

            for (size_t i = 0; i < enc_X.size(); i++) {
                evaluator.mod_switch_to_inplace(enc_X[i], chain_depth - 9); 
            }
            

            enc_X = CtrlFormer_Layer_Forward(
                context,
                enc_X,
                relin_keys,
                gal_keys,
                bootstrapper,
                public_key,
                secret_key,
                /*exp_coff*/ exp_coeff,
                /*lut_for_softmax*/lut_coeff_softmax,
                /*lut_for_gelu*/lut_coeff_gelu,
                to_string(layer_idx),
                /*is_debug*/true
            );

            // save enc_X to checkpoint
            cout << "Saving checkpoint for layer " << layer_idx << " ..." << endl;
            std::vector<std::vector<double>> hidden_states(128, vector<double>(768));
            // decrypt and decode
            {
                PhantomPlaintext pt_check;
                vector<vector<double>> dcd_check(768, vector<double>(32768));
                vector<vector<double>> dcd_check_(768, vector<double>(128));
                for (size_t i = 0; i < 768; i++) {
                    decryptor.decrypt(enc_X[i], pt_check);
                    encoder.decode(pt_check, dcd_check[i]);
                }
                for (size_t i = 0; i < 768; ++i) {
                    for (size_t j = 0; j < 128; ++j) {
                        hidden_states[j][i] = dcd_check[i][j];
                    }
                }
                pnr.save_checkpoint("../src/data/checkpoints", hidden_states, layer_idx);
            }
        }
    }
}