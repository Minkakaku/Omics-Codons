"""Train scVI then scANVI from sparse, unnormalized RNA counts exported by R."""
import argparse
from datetime import datetime
import os
from pathlib import Path
import sys

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--work", type=Path, default=Path("00-data/processed/scANVI"))
parser.add_argument("--batch-key", default="batch")
parser.add_argument("--accelerator", choices=["gpu", "cpu"], default="gpu")
parser.add_argument("--seed", type=int, default=1001)
parser.add_argument("--latent", type=int, default=20)
parser.add_argument("--batch-size", type=int, default=512)
parser.add_argument("--scvi-epochs", type=int, default=40)
parser.add_argument("--scanvi-epochs", type=int, default=20)
args = parser.parse_args()
if min(args.latent, args.scvi_epochs, args.scanvi_epochs, args.batch_size) < 2:
    parser.error("Use at least two epochs, latent dimensions and cells per batch.")
for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "4"

import numpy as np
import pandas as pd
import scipy.io as sio
import torch
import scvi
import anndata as ad
from lightning.pytorch.callbacks import Callback

work = args.work
src = work / "input"
scvi.settings.seed = args.seed
torch.set_num_threads(4)
torch.set_num_interop_threads(1)
print(datetime.now(), sys.version, "torch", torch.__version__, "scvi", scvi.__version__)
print(vars(args))
if args.accelerator == "gpu":
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA unavailable. Select --accelerator cpu explicitly for a CPU run.")
    print(torch.cuda.get_device_name(0), "CUDA", torch.version.cuda)
    torch.set_float32_matmul_precision("high")

obs = pd.read_csv(src/"obs.csv", dtype=str, keep_default_na=False).set_index("cell_id")
var = pd.read_csv(src/"features.csv", dtype=str, keep_default_na=False).set_index("feature")
x = sio.mmread(src/"counts.mtx").T.tocsr().astype(np.float64)
if x.shape != (len(obs), len(var)) or any(not i.is_unique or "" in i for i in [obs.index, var.index]):
    raise ValueError("Invalid feature or cell identifiers or matrix dimensions.")
if not (np.isfinite(x.data) & (x.data >= 0) & (x.data == np.floor(x.data))).all():
    raise ValueError("Expected nonnegative integer counts.")
np.testing.assert_array_equal(np.asarray(x.sum(axis=1)).ravel(), pd.to_numeric(obs.library_size))
np.testing.assert_array_equal(np.asarray(x.sum(axis=0)).ravel(), pd.to_numeric(var.total))
if (pd.to_numeric(obs.library_size) <= 0).any():
    raise ValueError("At least one cell has zero counts on the selected features.")
if args.batch_key in ("seed_label", "library_size") or (obs[[args.batch_key,"seed_label"]] == "").any().any():
    raise ValueError("Provide complete batch and seed_label columns. Use Unknown for unlabeled cells.")
labels = set(obs.seed_label) - {"Unknown"}
if len(labels) < 2 or "Unknown" not in set(obs.seed_label):
    raise ValueError("Supply at least two labeled classes and some unlabeled cells.")
a = ad.AnnData(X=x.astype(np.float32), obs=obs[[args.batch_key, "seed_label"]].copy(),
               var=pd.DataFrame(index=var.index))
print(datetime.now(), a, "total UMI", int(x.sum()), "seeds", (obs.seed_label!="Unknown").sum())
del x

class Report(Callback):
    def on_train_epoch_end(self, trainer, pl_module):
        stats = {k: round(float(v), 4) for k, v in trainer.callback_metrics.items()
                 if k in {"elbo_train", "elbo_validation", "train_loss_epoch", "validation_loss", "classification_loss_validation"}}
        print(datetime.now(), trainer.current_epoch + 1, stats, flush=True)

def fit(model, name, epochs, warmup):
    print(datetime.now(), name, flush=True)
    model.train(max_epochs=epochs, train_size=0.9, batch_size=args.batch_size,
                accelerator=args.accelerator, devices=1, check_val_every_n_epoch=2,
                plan_kwargs=dict(n_epochs_kl_warmup=warmup),
                callbacks=[Report()], enable_progress_bar=False, enable_checkpointing=False,
                default_root_dir=str(work))
    print(name, "trained on", model.device)
    if args.accelerator == "gpu" and model.device.type != "cuda":
        raise RuntimeError("Expected training on CUDA.")
    hist = pd.concat([v.iloc[:,0].rename(k) for k,v in model.history.items() if len(v)], axis=1)
    hist.to_csv(work/(name + "_history.csv"))
    model.save(str(work/name), overwrite=True, save_anndata=False)

scvi.model.SCVI.setup_anndata(a, batch_key=args.batch_key)
base = scvi.model.SCVI(a, n_latent=args.latent, n_layers=1, n_hidden=128, gene_likelihood="nb")
fit(base, "scVI", args.scvi_epochs, min(15, args.scvi_epochs // 2))
net = scvi.model.SCANVI.from_scvi_model(base, labels_key="seed_label", unlabeled_category="Unknown")
fit(net, "scANVI", args.scanvi_epochs, 1)
z = net.get_latent_representation(give_mean=True, batch_size=args.batch_size)
p = net.predict(soft=True, batch_size=args.batch_size)
if z.shape != (len(obs), args.latent) or not np.isfinite(z).all() or not p.index.equals(obs.index):
    raise ValueError("Invalid embedding or prediction index.")
if set(p.columns) != labels or not np.isfinite(p.to_numpy()).all() or not p.ge(0).all().all():
    raise ValueError("Invalid prediction classes or probabilities.")
np.testing.assert_allclose(p.sum(axis=1), 1, atol=1e-5)
frame = pd.DataFrame(z, index=obs.index, columns=[f"SCANVI_{j+1}" for j in range(args.latent)])
frame["predicted"] = p.idxmax(axis=1)
frame["probability"] = p.max(axis=1)
frame["seed_label"] = obs.seed_label
frame["split"] = "unused"
frame.iloc[net.train_indices, -1] = "train"
frame.iloc[net.validation_indices, -1] = "validation"
if set(frame.loc[frame.split=="train", "seed_label"]) - {"Unknown"} != labels:
    raise RuntimeError("A class lacks training seeds. Provide more labels for rare classes.")
p.to_csv(work/"probabilities.csv", index_label="cell_id")
frame.to_csv(work/"latent.csv", index_label="cell_id", float_format="%.10g")
print(datetime.now(), "Finished", z.shape, p.shape)
