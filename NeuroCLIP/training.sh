#!/bin/bash
# NeuroCLIP training
#
# NeuroCLIP is obtained by full-parameter fine-tuning of OmiCLIP (CoCa ViT-L/14)
# on paired H&E image patches and gene sentences, using the OpenCLIP training code.
#
# Requirements:
#   pip install "open_clip_torch[training]==3.1.0"
#   1 GPU (trained on a single GPU, ~2 h per epoch for ~835k pairs)
#
# Inputs:
#   TRAIN_CSV   CSV with two required columns:
#                 img_path  path to an image patch
#                 label     gene sentence (space-separated gene symbols)
#   PRETRAINED  OmiCLIP checkpoint (checkpoint.pt from https://huggingface.co/WangGuangyuLab/Loki)

TRAIN_CSV=/path/to/train.csv
PRETRAINED=/path/to/omiclip/checkpoint.pt
OUT_DIR=./logs
RUN_NAME=neuroclip_coca_ViT-L-14

python -m open_clip_train.main \
    --dataset-type csv \
    --train-data "${TRAIN_CSV}" \
    --csv-img-key img_path \
    --csv-caption-key label \
    --csv-separator ',' \
    --model coca_ViT-L-14 \
    --pretrained "${PRETRAINED}" \
    --batch-size 64 \
    --lr 5e-6 \
    --wd 0.1 \
    --warmup 1000 \
    --epochs 10 \
    --workers 8 \
    --precision amp \
    --seed 0 \
    --save-frequency 1 \
    --save-most-recent \
    --logs "${OUT_DIR}" \
    --name "${RUN_NAME}" \
    --report-to tensorboard

# Defaults used by open_clip (not set above):
#   optimizer AdamW (beta1 0.9, beta2 0.98, eps 1e-6), cosine LR schedule,
#   CoCa loss weights: caption 2.0, contrastive 1.0.
# The released model uses the checkpoint from epoch 3.
