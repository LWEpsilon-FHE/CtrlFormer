#pragma once
#include <string>
#include <vector>
#include <complex>
struct checkpoints{
    int layer_idx;
    std::vector<std::vector<double>> hidden_states;
};

class PnR {
public:


    int heads_num;
    int head_size;
    int batch_size;
    int seq_len, valid_seq_len;
    double scale_for_qkt;

    // Attention (SelfAttention)
    std::vector<std::vector<double>> query_weight, value_weight, key_weight, running_denominator;
    std::vector<std::vector<double>> query_bias, key_bias, value_bias;
    std::vector<double> inputs;
    std::vector<std::vector<double>> embedded_inputs, real_attention;
    // all results
    std::vector<std::vector<double>> real_Q, real_K, real_V;
    std::vector<std::vector<std::complex<double>>> real_Q_cplx, real_K_cplx, real_V_cplx;
    std::vector<std::vector<std::vector<double>>> real_QKT = std::vector<std::vector<std::vector<double>>>(12, std::vector<std::vector<double>>(128, std::vector<double>(128)));
    std::vector<std::vector<std::vector<double>>> real_aftXControl = std::vector<std::vector<std::vector<double>>>(12, std::vector<std::vector<double>>(128, std::vector<double>(128)));
    std::vector<std::vector<std::complex<double>>> real_attention_output_cplx;
    // complex preprocessing results
    std::vector<std::vector<std::complex<double>>> query_weight_cplx, key_weight_cplx, value_weight_cplx;
    std::vector<std::vector<std::complex<double>>> query_bias_cplx, key_bias_cplx, value_bias_cplx;

    // mask for V: shape conceptually [seq_len], broadcast later
    // optimization for handle varied valid seq len during inference through batch
    std::vector<double> att_mask_for_v = std::vector<double>(32768, 0.0);


    // BertOutput (Self Output)
    std::vector<std::vector<double>> self_output_dense_weight, self_output_dense_bias;
    std::vector<std::vector<double>> self_output_LayerNorm_weight, self_output_LayerNorm_bias;
    std::vector<std::vector<double>> real_self_output;
    // all results
    std::vector<std::vector<double>> real_self_output_aft_linear = std::vector<std::vector<double>>(128, std::vector<double>(12 * 64)), real_self_output_aft_LayerNorm = std::vector<std::vector<double>>(128, std::vector<double>(12 * 64));

    std::vector<std::vector<std::complex<double>>> self_output_dense_weight_cplx, self_output_dense_bias_cplx;

    // Intermediate
    std::vector<std::vector<double>> intermediate_dense_weight, intermediate_dense_bias;
    std::vector<std::vector<double>> real_intermediate_output;
    // all results
    std::vector<std::vector<std::complex<double>>> real_intermediate_aft_linear;
    std::vector<std::vector<double>> real_intermediate_aft_gelu;
    // complex preprocessing results
    std::vector<std::vector<std::complex<double>>> intermediate_dense_weight_cplx, intermediate_dense_bias_cplx;

    // Final Output
    std::vector<std::vector<double>> final_output_dense_weight, final_output_dense_bias;
    std::vector<std::vector<double>> final_output_LayerNorm_weight, final_output_LayerNorm_bias;
    std::vector<std::vector<double>> real_final_output;
    // all results
    std::vector<std::vector<double>> real_final_output_aft_linear, real_final_output_aft_LayerNorm;

    // complex preprocessing results
    std::vector<std::vector<std::complex<double>>> final_output_dense_weight_cplx, final_output_dense_bias_cplx;

    explicit PnR(const std::string& config= "bert_base");

    void load_all_data(const std::string& root = ".");

    bool check_results(const std::vector<std::vector<double>>& results, const std::vector<std::vector<double>>& real_results);

    bool check_complex_double_results(const std::vector<std::vector<std::complex<double>>>& results,
                               const std::vector<std::vector<double>>& real_results);
    
    bool check_complex_results(const std::vector<std::vector<std::complex<double>>>& results,
                               const std::vector<std::vector<std::complex<double>>>& real_results);

    // double or complex transpose
    template <typename T>
    std::vector<std::vector<T>> transpose(const std::vector<std::vector<T>>& mat) {
        if (mat.empty()) return {};
        size_t rows = mat.size();
        size_t cols = mat[0].size();
        std::vector<std::vector<T>> transposed(cols, std::vector<T>(rows));
        for (size_t i = 0; i < rows; ++i) {
            for (size_t j = 0; j < cols; ++j) {
                transposed[j][i] = mat[i][j];
            }
        }
        return transposed;
    }

    checkpoints load_checkpoint(const std::string& root);
    void save_checkpoint(const std::string& root, std::vector<std::vector<double>> hidden_states, int layer_idx);

private:

    void load_self_attention(const std::string& root);
    void load_self_output(const std::string& root);
    void load_intermediate(const std::string& root);
    void load_final_output(const std::string& root);

    void preprocess_all_data();
    void preprocess_self_attention();
    void preprocess_self_output();
    void preprocess_intermediate();
    void preprocess_final_output();
    void verify_single_layer();
};