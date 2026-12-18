# CtrlFormer Ciphertext Experiments
This is the experimental code for Ciphertext implementation of CtrlFormer.

Note: This experiment was conducted on H200 GPU.

# To install 
## 1. Requirements
```
CUDA version=11.8
cmake version>=3.20
gcc,g++ version=11.4.0
OpenMP version=4.5
```
## 2. Install & Run

```
sudo apt update
sudo apt install cmake g++ git libntl-dev libssl-dev libgmp-dev pkg-config

# change CMAKE_CUDA_COMPILER in CMakeLists.txt point to your cuda-11.8

cmake -S . -B build
cd build
make

# To run without stream parallel (single thread)

CUDA_VISIBLE_DEVICES=0 OMP_NUM_THREADS=1 ./test
```
