# NeuroCLIP training

NeuroCLIP is obtained by full-parameter fine-tuning of OmiCLIP (CoCa ViT-L/14) on paired H&E image patches and gene sentences, using the [open_clip](https://github.com/mlfoundations/open_clip) training code.

## Setup

```bash
pip install "open_clip_torch[training]==3.1.0"
```

Download the OmiCLIP checkpoint (`checkpoint.pt`) from [Hugging Face](https://huggingface.co/WangGuangyuLab/Loki). It is used as the starting point for fine-tuning.

## Training data

A CSV file with two columns:

| Column | Content |
|---|---|
| `img_path` | Path to an H&E image patch |
| `label` | Gene sentence (space-separated gene symbols, ranked by expression) |

## Training

Set `TRAIN_CSV` and `PRETRAINED` in `training.sh`, then run:

```bash
bash training.sh
```

Training uses a single GPU. Checkpoints are saved after every epoch under `./logs`.

## Weights

The trained NeuroCLIP weights (`NeuroCLIP.pt`, CoCa ViT-L/14) can be downloaded from [Google Drive](https://drive.google.com/file/d/1UltrWqggNDKcbwD-4-PQwB-v6I8IGFYD/view?usp=sharing).

After downloading, verify the file:

```bash
md5sum NeuroCLIP.pt
# b540618edcfa2989810cf687983b3b66  NeuroCLIP.pt
```
