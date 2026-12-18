# CtrlFormer Plaintext Experiment
This is the experimental code for plaintext implementation of CtrlFormer

# To install

```pip install -r requirements.txt```

# To run

* 1. Softmax_Mod.ipynb: It contains the distillation code of XControl only (XControl + LayerNorm) model.
* 2. LN_Mod.ipynb: It contains the distillation code of DSA only (softmax + DSA) model.
* 3. BothMod.ipynb: It contains the distillation code of CtrlFormer (XControl + DSA) model.

# To test and submit

* 1. verify.ipynb: choose the model and predict on GLUE benchmark
* 2. submit.ipynb: convert results to submission.zip