args = {
    'warmup' : 1000,
    'norm' : 10.0,
    'epoch' : 1000,
    'decay' : 0.01,
    'batch_size' : 64,
    'per_device_eval_batch_size' : 128,
    'lr' : 5e-5,
}


tasks = ['rte','mrpc','sst2','boolq']

baseline = {
    'pretrain':'google-bert/bert-base-uncased',
    'softmax':'softmax',
    'early_stopping':10,
    'load':True,
    'p':0,'c':0,'l':0,
    'distill':0,
    'step':0,
    'sl':128,
}

ours = {
    'pretrain':'google-bert/bert-base-uncased',
    'softmax':'power',
    'early_stopping':20,
    'load':True,
    'p':5,'c':5,'l':1.0,
    'distill':3,
    'step':0, 
    'sl':128,
}

our_mod = {
    'pretrain':'google-bert/bert-base-uncased',
    'softmax':'hardmax',
    'early_stopping':20,
    'load':True,
    'p':5,'c':5,'l':1.0, # unused
    'k':1.0,'b':1.0,
    'distill':4,
    'step':0, 
    'sl':128,
}

our_ln_mod = {
    'pretrain':'google-bert/bert-base-uncased',
    'softmax':'LNmod',
    'early_stopping':20,
    'load':True,
    'p':5,'c':5,'l':1.0, # unused
    'k':1.0,'b':1.0, 'C':1.0,
    'distill':5,
    'step':0, 
    'sl':128,
}

our_both_mod = {
    'pretrain':'google-bert/bert-base-uncased',
    'softmax':'BothMod',
    'early_stopping':20,
    'load':True,
    'p':5,'c':5,'l':1.0, # unused
    'k':1.0,'b':1.0, 'C':1.0,
    'distill':6,
    'step':0, 
    'sl':128,
}

# softmax -> bert
# hardmax -> XControl only
# LNMod -> DSA only
# BothMod -> both