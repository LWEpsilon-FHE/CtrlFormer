#include "Parms_n_Results.cuh"
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <iostream>
#include <cmath>
#include <regex>
#include <filesystem>
#include <algorithm>
namespace fs = std::filesystem;
using std::cout;
using std::endl;

inline double gelu_erf(double x) {
    return 0.5 * x * (1.0 + std::erf(x / std::sqrt(2.0)));
}


inline std::vector<std::vector<double>> readCSV(const std::string& filename, char delimiter = ',') {
    std::ifstream file(filename);
    std::vector<std::vector<double>> data;
    std::string line;

    if (!file.is_open()) {
        throw std::runtime_error("Cannot open file: " + filename);
    }

    while (std::getline(file, line)) {
        std::vector<double> row;
        std::stringstream ss(line);
        std::string cell;

        while (std::getline(ss, cell, delimiter)) {
            if (!cell.empty()) {
                row.push_back(std::stod(cell)); // to double
            } else {
                row.push_back(0.0); 
            }
        }

        data.push_back(row);
    }

    file.close();
    return data;
}


PnR::PnR(const std::string& config) {
    if (config == "bert_base") {
        heads_num = 12;
        head_size = 64;
        batch_size = 256;
        seq_len   = 128;
        scale_for_qkt = 1/(sqrt((double)head_size) + 1e-10);
    } else {
        throw std::invalid_argument("Unsupported config: " + config);
    }
}

checkpoints PnR::load_checkpoint(const std::string& root) {
    // if root does not exist, create it
    if (!fs::exists(root)) {
        // create directory
        fs::create_directory(root);
    }

    checkpoints cp;
    cp.layer_idx = -1;
    // search for the biggest layer_idx in the folder
    std::regex re(R"(layer_(\d+)_output\.csv$)");
    for (const auto& entry : fs::directory_iterator(root)) {
        if (!entry.is_regular_file()) continue;

        const std::string name = entry.path().filename().string();
        std::smatch m;
        if (!std::regex_match(name, m, re)) continue;

        int id = std::stoi(m[1].str());

        if (id > cp.layer_idx) {
            cp.layer_idx = id;
        }
    }

    // load the file
    if (cp.layer_idx == -1){
        // retrive from layer_0_inputs
        std::string p = "./layer_0/Attention/BertSelfAttention/allresults/embedded_inputs.csv";
        cp.hidden_states = readCSV(p);
    } else {
        std::string filename = root + "/layer_" + std::to_string(cp.layer_idx) + "_output.csv";
        cp.hidden_states = readCSV(filename);
    }
    
    return cp;
    
}

void PnR::save_checkpoint(const std::string& root, std::vector<std::vector<double>> hidden_states, int layer_idx) {
    // if root does not exist, create it
    if (!fs::exists(root)) {
        // create directory
        fs::create_directory(root);
    }

    std::string filename = root + "/layer_" + std::to_string(layer_idx) + "_output.csv";
    std::ofstream file(filename);

    if (!file.is_open()) {
        throw std::runtime_error("Cannot open file for writing: " + filename);
    }

    for (const auto& row : hidden_states) {
        for (size_t j = 0; j < row.size(); ++j) {
            file << row[j];
            if (j < row.size() - 1) {
                file << ",";
            }
        }
        file << "\n";
    }

    file.close();
}

bool PnR::check_results(const std::vector<std::vector<double>>& results,
                        const std::vector<std::vector<double>>& real_results) {
    const double atol = 1;
    auto real_results_ = real_results;
    auto results_ = results;

    if (results.size() == 128 && results[0].size() != 128) {
        results_ = transpose(results);
        real_results_ = transpose(real_results);
    }
    
    if (results_.empty()) throw std::runtime_error("Results are empty"); // or false, depends on your semantics

    double sum_abs = 0.0;
    double sum_diff = 0.0;
    double sum_diff2 = 0.0;
    double max_abs = 0.0;
    size_t count = 0;

    for (size_t i = 0; i < results_.size(); ++i) {
        if (results_[i].size() != real_results_[i].size()) return false;
        for (size_t j = 0; j < valid_seq_len; ++j) {
            const double diff = results_[i][j] - real_results_[i][j];
            const double abs_diff = std::abs(diff);
            if (abs_diff > atol) {
                cout << "Mismatch at (" << i << ", " << j << "): result = " << results_[i][j]
                     << ", real = " << real_results_[i][j] << ", abs_diff = " << abs_diff << endl;
            }

            sum_abs += abs_diff;
            sum_diff += diff;
            sum_diff2 += diff * diff;
            if (abs_diff > max_abs) max_abs = abs_diff;

            ++count;
        }
    }

    if (count == 0) throw std::runtime_error("No elements to compare");

    const double mean_abs = sum_abs / static_cast<double>(count);
    const double mean_diff = sum_diff / static_cast<double>(count);
    const double var_diff = (sum_diff2 / static_cast<double>(count)) - (mean_diff * mean_diff);
    const double std_diff = (var_diff > 0.0) ? std::sqrt(var_diff) : 0.0;

    std::cout << "Mean abs diff: " << mean_abs << "\n";
    std::cout << "Max  abs diff: " << max_abs << "\n";
    std::cout << "Mean diff    : " << mean_diff << "\n";
    std::cout << "Std  diff    : " << std_diff << "\n";

    // 2) decide pass/fail
    return max_abs <= atol;
}

bool PnR::check_complex_double_results(const std::vector<std::vector<std::complex<double>>>& results,
                               const std::vector<std::vector<double>>& real_results) {
    // convert complex results to double (magnitude)
    std::vector<std::vector<double>> results_raw(results.size(), std::vector<double>(results[0].size() * 2));
    for (size_t i = 0; i < results.size(); ++i) {
        for (size_t j = 0; j < results[i].size(); ++j) {
            results_raw[i][j] = results[i][j].real();
            results_raw[i][j + results[i].size()] = results[i][j].imag();
        }
    }
    
    return check_results(results_raw, real_results);
}

bool PnR::check_complex_results(const std::vector<std::vector<std::complex<double>>>& results,
                               const std::vector<std::vector<std::complex<double>>>& real_results) {
    // convert complex results to double (magnitude)
    std::vector<std::vector<double>> results_raw(results.size(), std::vector<double>(results[0].size() * 2));
    std::vector<std::vector<double>> real_results_raw(real_results.size(), std::vector<double>(real_results[0].size() * 2));
    
    for (size_t i = 0; i < results.size(); ++i) {
        for (size_t j = 0; j < results[i].size(); ++j) {
            results_raw[i][j] = results[i][j].real();
            results_raw[i][j + results[i].size()] = results[i][j].imag();
        }
    }
    for (size_t i = 0; i < real_results.size(); ++i) {
        for (size_t j = 0; j < real_results[i].size(); ++j) {
            real_results_raw[i][j] = real_results[i][j].real();
            real_results_raw[i][j + real_results[i].size()] = real_results[i][j].imag();
        }
    }
    
    return check_results(results_raw, real_results_raw);
}

void PnR::load_all_data(const std::string& root) {
    cout << "Loading all data from " << root << " ..." << endl;
    load_self_attention(root);
    load_self_output(root);
    load_intermediate(root);
    load_final_output(root);

    preprocess_all_data();
    verify_single_layer();
}


void PnR::preprocess_all_data() {
    preprocess_self_attention();
    preprocess_self_output();
    preprocess_intermediate();
    preprocess_final_output();
}

void PnR::preprocess_self_attention() {
    cout << "Preprocessing Self-Attention Data..." << endl;
    // query_weight and query_bias (Q1+iQ2) = concat(XW1 + iXW2 + b1 + ib2)
    // 1. Transpose
    auto query_weight_t = std::vector<std::vector<double>>(query_weight[0].size(), std::vector<double>(query_weight.size()));
    for (size_t i = 0; i < query_weight.size(); ++i) {
        for (size_t j = 0; j < query_weight[0].size(); ++j) {
            query_weight_t[j][i] = query_weight[i][j];
        }
    }
    // 2. Combine (768, 768) -> (768, 384): head(768, 64)->(768, 32) for each of 12 heads
    query_weight_cplx.resize(query_weight_t.size(), std::vector<std::complex<double>>(query_weight_t[0].size() / 2));
    for (size_t i = 0; i < heads_num; ++i) {
        for (size_t j = 0; j < head_size / 2; ++j) {
            for (size_t k = 0; k < query_weight_t.size(); ++k) {
                size_t col_real = i * head_size + j;
                size_t col_imag = i * head_size + j + head_size / 2;
                query_weight_cplx[k][i * (head_size / 2) + j] = std::complex<double>(query_weight_t[k][col_real], query_weight_t[k][col_imag]);
            }
        }
    }
    // query_bias
    query_bias_cplx.resize(1, std::vector<std::complex<double>>(query_bias.size() / 2));
    for (size_t i = 0; i < heads_num; ++i) {
        for (size_t j = 0; j < head_size / 2; ++j) {
            size_t col_real = i * head_size + j;
            size_t col_imag = i * head_size + j + head_size / 2;
            query_bias_cplx[0][i * (head_size / 2) + j] = std::complex<double>(query_bias[col_real][0], query_bias[col_imag][0]);
        }
    }
    // DEBUG
    cout << "Query Weight Size " << query_weight_cplx.size() << " x " << query_weight_cplx[0].size() << endl;
    cout << "Query Bias Size " << query_bias_cplx.size() << " x " << query_bias_cplx[0].size() << endl;

 


    // key_weight and key_bias (K - Ki) = concat(XW1 - iXW2 + b1 - ib2)
    // 1. Transpose
    auto key_weight_t = std::vector<std::vector<double>>(key_weight[0].size(), std::vector<double>(key_weight.size()));
    for (size_t i = 0; i < key_weight.size(); ++i) {
        for (size_t j = 0; j < key_weight[0].size(); ++j) {
            key_weight_t[j][i] = key_weight[i][j];
        }
    }
    // 2. Combine (768, 768) -> (768, 384): head(768, 64)->(768, 32) for each of 12 heads
    key_weight_cplx.resize(key_weight_t.size(), std::vector<std::complex<double>>(key_weight_t[0].size() / 2));
    for (size_t i = 0; i < heads_num; ++i) {
        for (size_t j = 0; j < head_size / 2; ++j) {
            for (size_t k = 0; k < key_weight_t.size(); ++k) {
                size_t col_real = i * head_size + j;
                size_t col_imag = i * head_size + j + head_size / 2;
                key_weight_cplx[k][i * (head_size / 2) + j] = std::complex<double>(key_weight_t[k][col_real], -1.0 * key_weight_t[k][col_imag]);
            }
        }
    }
    // key_bias
    key_bias_cplx.resize(1, std::vector<std::complex<double>>(key_bias.size() / 2));
    for (size_t i = 0; i < heads_num; ++i) {
        for (size_t j = 0; j < head_size / 2; ++j) {
            size_t col_real = i * head_size + j;
            size_t col_imag = i * head_size + j + head_size / 2;
            key_bias_cplx[0][i * (head_size / 2) + j] = std::complex<double>(key_bias[col_real][0], -1.0 * key_bias[col_imag][0]);
        }
    }

    // apply qkt_scale to weight and bias
    for (size_t i = 0; i < key_weight_cplx.size(); ++i) {
        for (size_t j = 0; j < key_weight_cplx[0].size(); ++j) {
            key_weight_cplx[i][j] *= scale_for_qkt;
        }
    }
    for (size_t j = 0; j < key_bias_cplx[0].size(); ++j) {
        key_bias_cplx[0][j] *= scale_for_qkt;
    }

    // DEBUG
    cout << "Key Weight Size " << key_weight_cplx.size() << " x " << key_weight_cplx[0].size() << endl;
    cout << "Key Bias Size " << key_bias_cplx.size() << " x " << key_bias_cplx[0].size() << endl;



    // value_weight and value_bias 0.5*(V1+iV2) = concat(XW1 + iXW2 + b1 + ib2), then apply att_mask_for_v later, 0.5 for conjecture
    // 1. Transpose
    auto value_weight_t = std::vector<std::vector<double>>(value_weight[0].size(), std::vector<double>(value_weight.size()));
    for (size_t i = 0; i < value_weight.size(); ++i) {
        for (size_t j = 0; j < value_weight[0].size(); ++j) {
            value_weight_t[j][i] = value_weight[i][j];
        }
    }
    // 2. Combine (768, 768) -> (768, 384): head(768, 64)->(768, 32) for each of 12 heads
    value_weight_cplx.resize(value_weight_t.size(), std::vector<std::complex<double>>(value_weight_t[0].size() / 2));
    for (size_t i = 0; i < heads_num; ++i) {
        for (size_t j = 0; j < head_size / 2; ++j) {
            for (size_t k = 0; k < value_weight_t.size(); ++k) {
                size_t col_real = i * head_size + j;
                size_t col_imag = i * head_size + j + head_size / 2;
                value_weight_cplx[k][i * (head_size / 2) + j] = std::complex<double>(0.5 * value_weight_t[k][col_real], 0.5 * value_weight_t[k][col_imag]);
            }
        }
    }
    // value_bias
    value_bias_cplx.resize(1, std::vector<std::complex<double>>(value_bias.size() / 2));
    for (size_t i = 0; i < heads_num; ++i) {
        for (size_t j = 0; j < head_size / 2; ++j) {
            size_t col_real = i * head_size + j;
            size_t col_imag = i * head_size + j + head_size / 2;
            value_bias_cplx[0][i * (head_size / 2) + j] = std::complex<double>(0.5 * value_bias[col_real][0], 0.5 * value_bias[col_imag][0]);
        }
    }

    // DEBUG
    cout << "Value Weight Size " << value_weight_cplx.size() << " x " << value_weight_cplx[0].size() << endl;
    cout << "Value Bias Size " << value_bias_cplx.size() << " x " << value_bias_cplx[0].size() << endl;

    // running denominator size
    for (size_t i = 0; i < running_denominator.size(); ++i) {
        for (size_t j = 0; j < running_denominator[i].size(); ++j) {
            running_denominator[i][j] = 1.0 / (running_denominator[i][j] + 1e-10);
        }
    }
    cout << "Running Denominator Size " << running_denominator.size() << " x " << running_denominator[0].size() << endl;
    if (running_denominator.size() != 12 || running_denominator[0].size() != 128) {
    throw std::runtime_error("running_denominator shape mismatch");
    }
}

void PnR::preprocess_self_output() {
    cout << "Preprocessing Self-Output Data..." << endl;
    // 1. Transpose and Transform dense weight and bias to complex form
    // dense weight
    self_output_dense_weight_cplx.resize(self_output_dense_weight[0].size(), std::vector<std::complex<double>>(self_output_dense_weight.size()));
    for (size_t i = 0; i < self_output_dense_weight.size(); ++i) {
        for (size_t j = 0; j < self_output_dense_weight[0].size(); ++j) {
            self_output_dense_weight_cplx[j][i] = std::complex<double>(self_output_dense_weight[i][j], 0.0);
        }
    }
    // dense bias
    self_output_dense_bias_cplx.resize(1, std::vector<std::complex<double>>(self_output_dense_bias.size()));
    for (size_t j = 0; j < self_output_dense_bias.size(); ++j) {
        self_output_dense_bias_cplx[0][j] = std::complex<double>(self_output_dense_bias[j][0], 0.0);
    }

    // even row / 2i, odd row / 2
    for (size_t i = 0; i < heads_num * 2; ++i) {
        for (size_t j = 0; j < head_size / 2; ++j){
            for (size_t k = 0; k < heads_num * head_size; ++k) {
                if (i % 2 == 1) {
                    self_output_dense_weight_cplx[32*i + j][k] /= std::complex<double>(0.0, 2.0);
                } else {
                    self_output_dense_weight_cplx[32*i + j][k] /= std::complex<double>(2.0, 0.0);
                }
            }
        }
    }

    // DEBUG
    cout << "Self-Output Dense Weight Size " << self_output_dense_weight_cplx.size() << " x " << self_output_dense_weight_cplx[0].size() << endl;
    cout << "Self-Output Dense Bias Size " << self_output_dense_bias_cplx.size() << " x " << self_output_dense_bias_cplx[0].size() << endl;

}

void PnR::preprocess_intermediate() {
    cout << "Preprocessing Intermediate Data..." << endl;
    // transpose
    auto intermediate_dense_weight_t = std::vector<std::vector<double>>(intermediate_dense_weight[0].size(), std::vector<double>(intermediate_dense_weight.size()));
    for (size_t i = 0; i < intermediate_dense_weight.size(); ++i) {
        for (size_t j = 0; j < intermediate_dense_weight[0].size(); ++j) {
            intermediate_dense_weight_t[j][i] = intermediate_dense_weight[i][j];
        }
    }
    // combine left and right half into complex form
    intermediate_dense_weight_cplx.resize(intermediate_dense_weight_t.size(), std::vector<std::complex<double>>(intermediate_dense_weight_t[0].size() / 2));
    for (size_t i = 0; i < intermediate_dense_weight_t.size(); ++i) {
        for (size_t j = 0; j < intermediate_dense_weight_t[0].size() / 2; ++j) {
            size_t col_real = j;
            size_t col_imag = j + intermediate_dense_weight_t[0].size() / 2;
            intermediate_dense_weight_cplx[i][j] = std::complex<double>(intermediate_dense_weight_t[i][col_real], intermediate_dense_weight_t[i][col_imag]);
        }
    }
    // bias
    intermediate_dense_bias_cplx.resize(1, std::vector<std::complex<double>>(intermediate_dense_bias.size() / 2));
    for (size_t j = 0; j < intermediate_dense_bias.size() / 2; ++j) {
        size_t col_real = j;
        size_t col_imag = j + intermediate_dense_bias.size() / 2;
        intermediate_dense_bias_cplx[0][j] = std::complex<double>(intermediate_dense_bias[col_real][0], intermediate_dense_bias[col_imag][0]);
    }

    // DEBUG
    cout << "Intermediate Dense Weight Size " << intermediate_dense_weight_cplx.size() << " x " << intermediate_dense_weight_cplx[0].size() << endl;
    cout << "Intermediate Dense Bias Size " << intermediate_dense_bias_cplx.size() << " x " << intermediate_dense_bias_cplx[0].size() << endl;
}

void PnR::preprocess_final_output() {
    cout << "Preprocessing Final-Output Data..." << endl;
    // complex version
    // // transpose
    // auto final_output_dense_weight_t = std::vector<std::vector<double>>(final_output_dense_weight[0].size(), std::vector<double>(final_output_dense_weight.size()));
    // for (size_t i = 0; i < final_output_dense_weight.size(); ++i) {
    //     for (size_t j = 0; j < final_output_dense_weight[0].size(); ++j) {
    //         final_output_dense_weight_t[j][i] = final_output_dense_weight[i][j];
    //     }
    // }
    // // combine left and right half into complex form
    // final_output_dense_weight_cplx.resize(final_output_dense_weight_t.size(), std::vector<std::complex<double>>(final_output_dense_weight_t[0].size() / 2));
    // for (size_t i = 0; i < final_output_dense_weight_t.size(); ++i) {
    //     for (size_t j = 0; j < final_output_dense_weight_t[0].size() / 2; ++j) {
    //         size_t col_real = j;
    //         size_t col_imag = j + final_output_dense_weight_t[0].size() / 2;
    //         final_output_dense_weight_cplx[i][j] = std::complex<double>(final_output_dense_weight_t[i][col_real], final_output_dense_weight_t[i][col_imag]);
    //     }
    // }
    // // bias
    // final_output_dense_bias_cplx.resize(1, std::vector<std::complex<double>>(final_output_dense_bias.size() / 2));
    // for (size_t j = 0; j < final_output_dense_bias[0].size() / 2; ++j) {
    //     size_t col_real = j;
    //     size_t col_imag = j + final_output_dense_bias[0].size() / 2;
    //     final_output_dense_bias_cplx[0][j] = std::complex<double>(final_output_dense_bias[col_real][0], final_output_dense_bias[col_imag][0]);
    // }
    // DEBUG
    cout << "Final-Output Dense Weight Size " << final_output_dense_weight.size() << " x " << final_output_dense_weight[0].size() << endl;
    cout << "Final-Output Dense Bias Size " << final_output_dense_bias.size() << " x " << final_output_dense_bias[0].size() << endl;
}

void PnR::load_self_attention(const std::string& root) {
    const std::string parms_home   = root + "/Attention/BertSelfAttention/parms";
    const std::string results_home = root + "/Attention/BertSelfAttention/allresults";

    query_weight = readCSV(parms_home + "/query_weight.csv");
    query_bias   = readCSV(parms_home + "/query_bias.csv");
    key_weight   = readCSV(parms_home + "/key_weight.csv");
    key_bias     = readCSV(parms_home + "/key_bias.csv");
    value_weight = readCSV(parms_home + "/value_weight.csv");
    value_bias   = readCSV(parms_home + "/value_bias.csv");
    running_denominator = readCSV(parms_home + "/running_denominator.csv");

    // inputs.csv 
    auto inputs_mat = readCSV(results_home + "/inputs.csv");
    inputs = inputs_mat.empty() ? std::vector<double>{} : inputs_mat[0];

    embedded_inputs = readCSV(results_home + "/embedded_inputs.csv");
    real_attention  = readCSV(results_home + "/real_attention.csv");

    // att_mask_for_v
    // Support inputs are not aligned!
    for (size_t b = 0; b < batch_size; ++b) {
        valid_seq_len = std::size_t(inputs/*batch*/.size());
        for (size_t j = 0; j < valid_seq_len; ++j) {
            att_mask_for_v[j*batch_size + b] = 1.0;
        }
    }
    

}


void PnR::load_self_output(const std::string& root) {
    const std::string parms_home   = root + "/Attention/SelfOutput/parms";
    const std::string results_home = root + "/Attention/SelfOutput/allresults";

    self_output_dense_weight      = readCSV(parms_home + "/self_output_dense_weight.csv");
    self_output_dense_bias        = readCSV(parms_home + "/self_output_dense_bias.csv");
    self_output_LayerNorm_weight  = readCSV(parms_home + "/self_output_LayerNorm_weight.csv");
    self_output_LayerNorm_bias    = readCSV(parms_home + "/self_output_LayerNorm_bias.csv");

    real_self_output = readCSV(results_home + "/real_self_output.csv");
}


void PnR::load_intermediate(const std::string& root) {
    const std::string parms_home   = root + "/Intermediate/parms";
    const std::string results_home = root + "/Intermediate/allresults";

    intermediate_dense_weight = readCSV(parms_home + "/intermediate_dense_weight.csv");
    intermediate_dense_bias   = readCSV(parms_home + "/intermediate_dense_bias.csv");

    real_intermediate_output  = readCSV(results_home + "/real_intermediate_output.csv");
}

void PnR::load_final_output(const std::string& root) {
    const std::string parms_home   = root + "/Output/parms";
    const std::string results_home = root + "/Output/allresults";

    final_output_dense_weight     = readCSV(parms_home + "/final_output_dense_weight.csv");
    final_output_dense_bias       = readCSV(parms_home + "/final_output_dense_bias.csv");
    final_output_LayerNorm_weight = readCSV(parms_home + "/final_output_LayerNorm_weight.csv");
    final_output_LayerNorm_bias   = readCSV(parms_home + "/final_output_LayerNorm_bias.csv");

    real_final_output = readCSV(results_home + "/real_final_output.csv");
}



void PnR::verify_single_layer() {
    // Plaintext verification
    cout << "^^^--------------------------" << endl;
    // embedded_inputs first row matmul with query_weight_cplx plus query_bias_cplx
    auto first_row = embedded_inputs[0];
    auto first_column = std::vector<std::complex<double>>(query_weight_cplx.size());
    for (size_t i = 0; i < query_weight_cplx.size(); ++i) {
        first_column[i] = query_weight_cplx[i][0];
    }
    // matmul
    std::complex<double> sum = 0.0;
    for (size_t i = 0; i < first_column.size(); ++i) {
        sum += first_row[i] * first_column[i];
    }
    sum += query_bias_cplx[0][0];
    cout << "Plaintext Verification Q[0][0]: " << sum << endl;
    cout << "---------------------------------vvv" << endl;


    // check embeded_inputs
    cout << "Embedded Inputs: ";
    for (size_t i = 0; i < 8; ++i) {
        cout << embedded_inputs[i][0] << " ";
    }
    cout << endl;

    cout << "^^^--------------------------" << endl;
    // Plaintext verification
    // QKT
    std::vector<std::vector<std::complex<double>>> Q(seq_len, std::vector<std::complex<double>>(heads_num * head_size /2, 0.0));
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < heads_num * head_size /2; ++j) {
            // matmul
            std::complex<double> sum = 0.0;
            for (size_t k = 0; k < query_weight_cplx.size(); ++k) {
                sum += embedded_inputs[i][k] * query_weight_cplx[k][j];
            }
            sum += query_bias_cplx[0][j];
            Q[i][j] = sum;
        }
    }
    // check
    cout << "Q: ";
    for (size_t i = 0; i < 8; ++i) {
        cout << Q[i][0] << " ";
    }
    cout << endl;
    // save real Q
    real_Q_cplx = Q;

    std::vector<std::vector<std::complex<double>>> K(seq_len, std::vector<std::complex<double>>(heads_num * head_size /2, 0.0));
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < heads_num * head_size /2; ++j) {
            // matmul
            std::complex<double> sum = 0.0;
            for (size_t k = 0; k < key_weight_cplx.size(); ++k) {
                sum += embedded_inputs[i][k] * key_weight_cplx[k][j];
            }
            sum += key_bias_cplx[0][j];
            K[i][j] = sum;
        }
    }
    // check
    cout << "K in plaintext: ";
    for (size_t i = 0; i < 8; ++i) {
        cout << K[i][0] / scale_for_qkt << " ";
    }
    cout << endl;

    cout << "K in ciphertext: ";
    for (size_t i = 0; i < 8; ++i) {
        cout << K[i][0] << " ";
    }
    cout << endl;
    // save real K
    real_K_cplx = K;

    // QK^T
    std::vector<std::vector<std::vector<double>>> QKT(
        heads_num,
        std::vector<std::vector<double>>(seq_len, std::vector<double>(seq_len, 0.0))
    );

    for (size_t h = 0; h < heads_num; ++h) {
        size_t base = h * (head_size / 2);
        for (size_t i = 0; i < seq_len; ++i) {
            for (size_t j = 0; j < seq_len; ++j) {
                double sum = 0.0;
                for (size_t t = 0; t < head_size / 2; ++t) {
                    auto prod = Q[i][base + t] * K[j][base + t];
                    sum += prod.real(); 
                }
                QKT[h][i][j] = sum;
            }
        }
    }
    // diag number check
    // cout << "QKT diag: ";
    // for (size_t i = 0; i < 8; ++i) {
    //     cout << QKT[0][i][i] << " ";
    // }
    // cout << endl;
    // save real QKT 
    auto QKT_diag = QKT;
    for (size_t h = 0; h < heads_num; ++h) {
        for (size_t i = 0; i < seq_len; ++i) {
            for (size_t j = 0; j < seq_len; ++j) {
                QKT_diag[h][i][j] = QKT[h][j][(j+i)%seq_len]; // store in rotated form
            }
        }
    }
    // simulate pre rotate
    int k = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(QKT_diag[0].size()))));
    int l = static_cast<int>(std::ceil(static_cast<double>(QKT_diag[0].size()) / k)); 
    for (size_t h = 0; h < heads_num; ++h) {
        for (size_t i = 0; i < l; ++i) {
            for (size_t j = 0; j < k; ++j) {
            int index = i * k + j;
            if (index >= QKT_diag[0].size()) {
                break;
            }
            auto &src = QKT_diag[h][index];
            if (src.empty()) {
                real_QKT[h][index] = src;
                continue;
            }

            int shift = (i * k) % static_cast<int>(src.size());
            std::rotate(src.begin(), src.end() - shift, src.end());

            real_QKT[h][index] = src;
            }
        }
    }
    cout << "check for saved QKT in diag form:";
    // for (size_t i = 0; i < 8; ++i) {
    //     cout << real_QKT[0][0][i] << " ";
    // }
    // for (size_t h = 0; h < heads_num; ++h) {
    //     cout << "Head " << h << ": "<< endl;
    //     for (size_t i = 0; i < real_QKT[0].size(); ++i) {
    //         for (size_t j = 0; j < real_QKT[0][0].size(); ++j) {
    //             cout << real_QKT[h][i][j] << " ";
    //         }
    //         cout << endl;
    //     }
    // }
    // cout << endl;

    // XControl module
    for (size_t h = 0; h < heads_num; ++h) {
        for (size_t i = 0; i < seq_len; ++i) {
            for (size_t j = 0; j < seq_len; ++j) {
                const double q = QKT[h][i][j];
                const double qt = q * 1.3;

                if (q < 0.0) {
                    // left = exp(min(qt, 0) - 1)
                    QKT[h][i][j] = std::exp(qt - 1.0);
                } else {
                    // right = exp(tanh(qt) - 1)
                    QKT[h][i][j] = std::exp(std::tanh(qt) - 1.0);
                }

                // due to conjecture add will x2
                QKT[h][i][j] *= 2.0;
            }
        }
    }
    // diag number check after XControl
    cout << "QKT diag after XControl in ciphertext: ";
    for (size_t i = 0; i < 8; ++i) {
        cout << QKT[0][i][i] << " ";
    }
    cout << endl;
    // save real QKT after XControl
    auto aftXControl_diag = QKT;
    for (size_t h = 0; h < heads_num; ++h) {
        for (size_t i = 0; i < seq_len; ++i) {
            for (size_t j = 0; j < seq_len; ++j) {
                aftXControl_diag[h][i][j] = QKT[h][j][(j+i)%seq_len]; // store in rotated form
            }
        }
    }
    // simulate pre rotate
    for (size_t h = 0; h < heads_num; ++h) {
        for (size_t i = 0; i < l; ++i) {
            for (size_t j = 0; j < k; ++j) {
            int index = i * k + j;
            if (index >= aftXControl_diag[0].size()) {
                break;
            }
            auto &src = aftXControl_diag[h][index];
            if (src.empty()) {
                real_aftXControl[h][index] = src;
                continue;
            }
            int shift = (i * k) % static_cast<int>(src.size());
            std::rotate(src.begin(), src.end() - shift, src.end());
            real_aftXControl[h][index] = src;
            }
        }
    }

    // cout << "check for saved QKT after XControl in diag form:";
    // for (size_t h = 0; h < heads_num; ++h) {
    //     cout << "Head " << h << ": ";
    //     for (size_t i = 0; i < real_aftXControl[0].size(); ++i) {
    //         for (size_t j = 0; j < real_aftXControl[0][0].size(); ++j) {
    //             cout << real_aftXControl[h][i][j] << " ";
    //         }
    //         cout << endl;
    //     }
    // }
    // cout << endl;


    // // For DEBUG
    // for (size_t i = 0; i < 12; ++i) {
    //     for (size_t j = 0; j < 128; ++j) {
    //         for (size_t k = 0; k < 128; ++k) {
    //             // set all heads the same for easier debug
    //             QKT[i][j][k] = QKT[0][j][k];
    //         }
    //     }
    // }

    //QKT_norm
    auto QKT_norm = QKT; // copy
    for (size_t h = 0; h < heads_num; ++h) {
        for (size_t i = 0; i < seq_len; ++i) {
            for (size_t j = 0; j < seq_len; ++j) {
                QKT_norm[h][i][j] = QKT[h][i][j] * running_denominator[h][i];
            }
        }
    }

    // diag number check after norm
    cout << "QKT diag after norm in plaintext: ";
    for (size_t i = 0; i < 8; ++i) {
        cout << QKT_norm[0][i][i] / 2.0 << " ";
    }
    cout << endl;

    // multiply V and apply attntion mask for V
    std::vector<double> single_attn_mask_for_v(128, 0.0);
    for (size_t i = 0; i < valid_seq_len; ++i) {
        single_attn_mask_for_v[i] = 1.0;
    }
    std::vector<std::vector<std::complex<double>>> V(seq_len, std::vector<std::complex<double>>(heads_num * head_size /2, 0.0));
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < heads_num * head_size /2; ++j) {
            // matmul
            std::complex<double> sum = 0.0;
            for (size_t k = 0; k < value_weight_cplx.size(); ++k) {
                sum += embedded_inputs[i][k] * value_weight_cplx[k][j];
            }
            sum += value_bias_cplx[0][j];
            V[i][j] = sum * single_attn_mask_for_v[i];
        }
    }
    // check
    cout << "V in ciphertext :";
    // for (size_t i = 0; i < 8; ++i) {
    //     cout << V[i][0] << " ";
    // }
    // for (size_t i = 0; i < V[0].size(); ++i) {
    //     for (size_t j = 0; j < V.size(); ++j) {
    //         cout << V[j][i] << " ";
    //     }
    //     cout << endl;
    // }
    // save real V
    real_V_cplx = V;
    cout << "V[40][0] = " << V[40][0] << " ";
    cout << endl;

    cout << "V in plaintext :";
    for (size_t i = 0; i < 8; ++i) {
        cout << V[i][0] * 2.0 << " ";
    }
    cout << endl;

    std::vector<std::vector<std::vector<std::complex<double>>>> attention_output(
        heads_num,
        std::vector<std::vector<std::complex<double>>>(seq_len, std::vector<std::complex<double>>(head_size / 2, 0.0))
    );
    std::vector<std::vector<std::vector<std::complex<double>>>> attention_output_ct(
        heads_num,
        std::vector<std::vector<std::complex<double>>>(seq_len, std::vector<std::complex<double>>(head_size / 2, 0.0))
    );
    for (size_t h = 0; h < heads_num; ++h) {
        size_t base = h * (head_size / 2);
        for (size_t i = 0; i < seq_len; ++i) {
            for (size_t t = 0; t < head_size / 2; ++t) {
                std::complex<double> sum = 0.0;
                std::complex<double> sum_ct = 0.0;
                for (size_t j = 0; j < seq_len; ++j) {
                    sum += QKT_norm[h][i][j] * V[j][base + t];
                    sum_ct += QKT[h][i][j] * V[j][base + t];
                }
                attention_output[h][i][t] = sum;
                attention_output_ct[h][i][t] = sum_ct;
            }
        }
    }

    // conjecture to expand back to full head size
    std::vector<std::vector<std::vector<std::complex<double>>>> attention_output_real_full(
        heads_num,
        std::vector<std::vector<std::complex<double>>>(seq_len, std::vector<std::complex<double>>(head_size, 0.0))
    );
    std::vector<std::vector<std::vector<std::complex<double>>>> attention_output_ct_full(
        heads_num,
        std::vector<std::vector<std::complex<double>>>(seq_len, std::vector<std::complex<double>>(head_size, 0.0))
    );
    for (size_t h = 0; h < heads_num; ++h) {
        for (size_t i = 0; i < seq_len; ++i) {
            for (size_t t = 0; t < head_size / 2; ++t) {
                // simply get the real part and imag part to two halves
                attention_output_real_full[h][i][t] = std::complex<double>(2 * attention_output[h][i][t].real(), 0.0);
                attention_output_real_full[h][i][t + head_size / 2] = std::complex<double>(0.0, 2 * attention_output[h][i][t].imag());

                attention_output_ct_full[h][i][t] = std::complex<double>(2 * attention_output_ct[h][i][t].real(), 0.0);
                attention_output_ct_full[h][i][t + head_size / 2] = std::complex<double>(0.0, 2 * attention_output_ct[h][i][t].imag());
            }
        }
    }

    // check
    cout << "Attention Output in ciphertext:";
    for (size_t i = 0; i < 8; ++i) {
        cout << attention_output_ct_full[0][i][0] << " ";
    }
    cout << endl;

    cout << "Attention Output in plaintext:";
    for (size_t i = 0; i < 8; ++i) {
        cout << attention_output_real_full[0][i][0] / 2.0 << " ";
    }
    cout << endl;

    // merge heads
    std::vector<std::vector<std::complex<double>>> attention_output_merged(seq_len, std::vector<std::complex<double>>(heads_num * head_size, 0.0));
    std::vector<std::vector<std::complex<double>>> attention_output_ct_merged(seq_len, std::vector<std::complex<double>>(heads_num * head_size, 0.0));
    for (size_t h = 0; h < heads_num; ++h) {
        size_t base = h * head_size;;
        for (size_t i = 0; i < seq_len; ++i) {
            for (size_t t = 0; t < head_size; ++t) {
                attention_output_merged[i][base + t] = attention_output_real_full[h][i][t];
                attention_output_ct_merged[i][base + t] = attention_output_ct_full[h][i][t];
            }
        }
    }
    // check
    cout << "Attention Output Merged in ciphertext:";
    // for (size_t i = 0; i < 8; ++i) {
    //     cout << attention_output_ct_merged[i][0] << " ";
    // }
    // for (size_t i = 0; i < attention_output_ct_merged[0].size(); ++i) {
    //     for (size_t j = 0; j < attention_output_ct_merged.size(); ++j) {
    //         cout << attention_output_ct_merged[j][i] << " ";
    //     }
    //     cout << endl;
    // }
    // cout << endl;
    // save real attention output merged
    real_attention_output_cplx = attention_output_ct_merged;

    // self output dense
    std::vector<std::vector<std::complex<double>>> self_output(seq_len, std::vector<std::complex<double>>(heads_num * head_size, 0.0));
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < heads_num * head_size; ++j) {
            // matmul
            std::complex<double> sum = 0.0;
            for (size_t k = 0; k < self_output_dense_weight_cplx.size(); ++k) {
                sum += attention_output_merged[i][k] * self_output_dense_weight_cplx[k][j];
            }
            sum += self_output_dense_bias_cplx[0][j];
            // store back
            self_output[i][j] = sum;
        }
    }
    // save self output before residual and norm
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < heads_num * head_size; ++j) {
            real_self_output_aft_linear[i][j] = self_output[i][j].real();
        }
    }

    // check
    cout << "Self Output Dense(ciphertext is same with plaintext):";
    for (size_t i = 0; i < 8; ++i) {
        cout << self_output[i][0] << " ";
    }
    cout << endl;

    // save self output before residual and norm
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < heads_num * head_size; ++j) {
            real_self_output_aft_linear[i][j] = self_output[i][j].real();
        }
    }

    // add residual connection
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < heads_num * head_size; ++j) {
            self_output[i][j] += embedded_inputs[i][j];
        }
    }

    // check
    cout << "Self Output with Residual Connection:";
    for (size_t i = 0; i < 8; ++i) {
        cout << self_output[i][0] << " ";
    }
    cout << endl;

    // norm: y = gamma * (x - mu) + beta
    std::vector<std::vector<std::complex<double>>> self_output_norm(seq_len, std::vector<std::complex<double>>(heads_num * head_size, 0.0));
    for (size_t i = 0; i < seq_len; ++i) {
        double mu = 0.0;
        for (size_t k = 0; k < heads_num * head_size; ++k) {
            mu += self_output[i][k].real();
        }
        mu /= static_cast<double>(heads_num * head_size);
        for (size_t j = 0; j < heads_num * head_size; ++j) {
            double x = self_output[i][j].real() - mu;
            self_output_norm[i][j] =
                x * self_output_LayerNorm_weight[j][0] +
                self_output_LayerNorm_bias[j][0];
        }
    }

    // check
    cout << "Self Output LayerNorm:";
    for (size_t i = 0; i < 8; ++i) {
        cout << self_output_norm[i][0] << " ";
    }
    cout << endl;
    // save self output after norm
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < heads_num * head_size; ++j) {
            real_self_output[i][j] = self_output_norm[i][j].real();
        }
    }

    // intermediate dense
    std::vector<std::vector<std::complex<double>>> intermediate_output(seq_len, std::vector<std::complex<double>>(intermediate_dense_weight_cplx[0].size(), 0.0));
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < intermediate_dense_weight_cplx[0].size(); ++j) {
            // matmul
            std::complex<double> sum = 0.0;
            for (size_t k = 0; k < intermediate_dense_weight_cplx.size(); ++k) {
                sum += self_output_norm[i][k] * intermediate_dense_weight_cplx[k][j];
            }
            sum += intermediate_dense_bias_cplx[0][j];
            // store back
            intermediate_output[i][j] = sum;
        }
    }

    // check
    cout << "Intermediate Output Dense:";
    for (size_t i = 0; i < 8; ++i) {
        cout << intermediate_output[i][0] << " ";
    }
    cout << endl;
    // save intermediate output before gelu
    real_intermediate_aft_linear = intermediate_output;


    // extract real part and imag part for gelu
    std::vector<std::vector<double>> intermediate_output_real(seq_len, std::vector<double>(intermediate_output[0].size() * 2, 0.0));
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < intermediate_output[0].size(); ++j) {
            intermediate_output_real[i][j] = intermediate_output[i][j].real();
            intermediate_output_real[i][j + intermediate_output[0].size()] = intermediate_output[i][j].imag();
        }
    }
    // gelu
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < intermediate_output_real[0].size(); ++j) {
            const double x = intermediate_output_real[i][j];
            intermediate_output_real[i][j] = gelu_erf(intermediate_output_real[i][j]);
        }
    }
    // check
    cout << "Intermediate Output Gelu:";
    for (size_t i = 0; i < 8; ++i) {
        cout << intermediate_output_real[i][0] << " ";
    }
    cout << endl;
    // save intermediate output after gelu
    real_intermediate_aft_gelu = intermediate_output_real;

    // final output dense
    std::vector<std::vector<double>> final_output(seq_len, std::vector<double>(final_output_dense_weight.size(), 0.0));
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < final_output_dense_weight.size(); ++j) {
            // matmul
            double sum = 0.0;
            for (size_t k = 0; k < final_output_dense_weight[0].size(); ++k) {
                sum += intermediate_output_real[i][k] * final_output_dense_weight[j][k];
            }
            sum += final_output_dense_bias[j][0];
            // store back
            final_output[i][j] = sum;
        }
    }

    // check
    cout << "Final Output Dense:";
    for (size_t i = 0; i < 8; ++i) {
        cout << final_output[i][0] << " ";
    }
    cout << endl;

    // add residual connection
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < final_output_dense_weight.size(); ++j) {
            final_output[i][j] += self_output_norm[i][j].real();
        }
    }

    // check
    cout << "Final Output with Residual Connection:";
    for (size_t i = 0; i < 8; ++i) {
        cout << final_output[i][0] << " ";
    }
    cout << endl;
    real_final_output_aft_linear = final_output;

    // norm: y = gamma * (x - mu) + beta
    std::vector<std::vector<double>> final_output_norm(seq_len, std::vector<double>(final_output_dense_weight.size(), 0.0));
    for (size_t i = 0; i < seq_len; ++i) {
        for (size_t j = 0; j < final_output_dense_weight.size(); ++j) {
            // compute mu
            double mu = 0.0;
            for (size_t k = 0; k < final_output_dense_weight.size(); ++k) {
                mu += final_output[i][k];
            }
            mu /= static_cast<double>(final_output_dense_weight.size());
            // normalize
            double x_norm = final_output[i][j] - mu;
            // shift
            final_output_norm[i][j] = x_norm * final_output_LayerNorm_weight[j][0] + final_output_LayerNorm_bias[j][0];
        }
    }

    // check
    cout << "Final Output LayerNorm:";
    for (size_t i = 0; i < 8; ++i) {
        cout << final_output_norm[i][0] << " ";
    }
    cout << endl;
    // save final output after norm
    

    check_results(final_output_norm, real_final_output);





    // {
    //     cout << "[DEBUG] W_self_complex column-block check (rows 0..7)" << endl;

    //     auto print_cols = [&](size_t c0) {
    //         cout << "cols [" << c0 << ".." << (c0 + 7) << "]" << endl;
    //         for (size_t r = 0; r < 8; ++r) {
    //             for (size_t c = c0; c < c0 + 8; ++c) {
    //                 auto z = self_output_dense_weight_cplx[r][c];
    //                 cout << "(" << real(z) << "," << imag(z) << ") ";
    //             }
    //             cout << endl;
    //         }
    //     };

    //     print_cols(0);    // block 0
    //     print_cols(32);   // block 1 (should flip real/imag vs block 0)
    // }


    cout << "---------------------------------vvv" << endl;
}
