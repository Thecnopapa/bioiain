import torch, math, shutil, os
import torchvision.transforms.v2.functional
import PIL

from torch.utils.tensorboard import SummaryWriter
from ..utilities import *
from ..utilities.strings import humanise
from . import DEVICE, USE_ALL_DEVICES, DEVICE_N

from .losses import *



class BaseModel(nn.Module):
    def __init__(
            self,
            name:str,
            in_shape:list|list|tuple,
            lr:float=0.001,
            batch_size:int=0,
            folder:str=os.path.join(SUBDIR_NAME, "models"),
            inference:bool=False,
            dry=False,
            embedding_class=None,
            **kwargs):
        log(1, "Initialising model...")
        if name == self:
            raise Exception("Do not add self when using super().__init__")
        super().__init__()
        self.data = getattr(self, "data", {})
        self.timestamp()
        self.data["dataname"] = name
        self.data["lr"] = lr
        self.data["folder"] = os.path.join(folder, self.__class__.__name__)
        self.data["epoch"] = 0
        self.data["path"] = False
        self.data["model"] = self.__class__.__name__
        self.data["embedding_class"] = embedding_class.__name__ if embedding_class is not None else None

        self.data["batch_size"] = batch_size
        self.mode = "default"
        self.writer = None
        self.dry = dry
        self.mounted = False
        if type(in_shape) is int:
            self.data["in_shape"] = [in_shape]
        else:
            self.data["in_shape"] = in_shape
        self.inference = inference
        os.makedirs(self.data["folder"], exist_ok=True)

        self.criterions = {
            "default": nn.MSELoss()
        }
        self.optimisers = {
            "default": {
                "layer_set": "default",
                "class":torch.optim.Adam,
                "kwargs":{"lr":self.data["lr"]},
            }
        }

        self.layers = {
            "default": {
            }
        }
        self.constant_layers = {}

        self.submodels = {}
        self.constant_submodels = {}

        self.running_loss = {"total":0, "default":0}
        self.batch_loss = {"current_n":0, "current_list":[], "cumulative":0, "n_batches": 0}
        #print(name)
        self.data["name"] = f"{self.__class__.__name__}_{name}"
        self._optimisers = {}
        self._schedulers = {}


        log(2, f"BaseModel initialised: {self.data['name']}")


    def __str__(self):
        return f"<bi.{self.__class__.__name__}: {self.name()} mounted={self.mounted}>"

    def _layer_str(self, name, layer):

        size=""
        np=""

        if hasattr(layer, "in_features"):
            size = f"\t({getattr(layer, 'in_features', '?')}x{getattr(layer, 'out_features', '?')})"
        elif hasattr(layer, "in_channels"):
            size = f"\t({getattr(layer, 'in_channels', '?')}->{getattr(layer, 'out_channels', '?')})"
            if hasattr(layer, "kernel_size"):
                size += f" [{'x'.join([ str(x) for x in getattr(layer, 'kernel_size')])}]:[{'·'.join([ str(x) for x in getattr(layer, 'stride')])}]"


        n_params = sum(lp.numel() for lp in layer.parameters())
        if n_params > 0:
            np = f"\tNp={humanise(n_params)}"

        return f"{name:<20s}\t--> {layer.__class__.__name__}{size:<20s}{np}"

    def __repr__(self):
        if not self.mounted:
            return str(self)
        try: crit = self.criterions[self.mode]
        except KeyError: crit = self.criterions.get('default', None)
        try: optim = self._optimisers[self.mode]
        except KeyError: optim = self.optimisers.get(self.mode, None)
        try: sche = self._schedulers[self.mode]
        except KeyError: sche = self._schedulers.get("default", None)
        try: layers = self.layers[self.mode]
        except KeyError: layers = self.layers.get("default", None)
        try: loss = self.running_loss[self.mode]
        except KeyError: loss = self.running_loss.get('default', None)

        return f"""
    <bi.{self.__class__.__name__}: {self.data['name']}
        - MODE: {self.mode}
        - optimiser: {optim.__class__.__name__ if optim is not None else ""}
        - criterion: {crit.__class__.__name__ if crit is not None else ""}
        - scheduler: {sche.__class__.__name__ if sche is not None else ""}
        - current epoch: {self.data['epoch']}
        - running loss: {loss if loss is not None else ""}
        - layers:\n{"\n".join([f'          - {self._layer_str(k,v)}' for k, v in layers.items()])}
        - total params: {self.n_params(human=True)}
    >
"""


    def json(self):
        return json.dumps(self.data, indent=4)

    def to(self, device=None):
        if not self.mounted:
            self._mount_submodels()
        if device is None:
            device = DEVICE
        for k in self.submodels.keys():
            if USE_ALL_DEVICES:
                self.submodels[k] = torch.nn.DataParallel(self.submodels[k], device_ids=DEVICE_N)
            else:
                self.submodels[k] = self.submodels[k].to(device)
        return self


    def n_params(self, model="mode", human=False):
        if model == "mode":
            model = self.mode
        model_params = sum(p.numel() for p in self.submodels[model].parameters())

        if human:
            return humanise(model_params)

        return model_params




    def mount(self):
        self._mount_submodels()
        return self

    def _mount_submodels(self):
        log(2, "Mounting submodels...")
        for k, layer_set in self.layers.items():
            self.submodels[k] = nn.Sequential(*[l.to(DEVICE) for l in layer_set.values()]).to(DEVICE)

        for k, layer_set in self.constant_layers.items():
            self.constant_submodels[k] = nn.Sequential(*[l.to(DEVICE) for l in layer_set.values()]).to(DEVICE)
            for const_l in self.constant_submodels[k]:
                nn.init.constant_(const_l.weight, 1.0)
                nn.init.constant_(const_l.bias, 0.0)

        if not self.inference:
            print(self.submodels)
            for o, op_data in self.optimisers.items():
                if type(op_data["layer_set"]) is str:
                    print("single layer", op_data["layer_set"])
                    params = self.submodels[op_data["layer_set"]].parameters()
                    #print(list(params))
                elif op_data["layer_set"] is None:
                    print("default_layer")
                    params = self.submodels[op_data["default"]].parameters()
                else:
                    print("multiple latyers")
                    params = []
                    for layer_set in op_data["layer_set"]:
                        params.extend([p for p in self.submodels[layer_set].parameters()])
                params = list(params)
                if sum([1 for _ in params]) == 0:
                     continue

                self._optimisers[o] = op_data["class"](params, **op_data.get("kwargs", {}))
                if self.optimisers[o].get("LRS", None) is not None:
                    self._schedulers[o] = op_data["LRS"](self._optimisers[o], **op_data.get("LRS_kwargs", {}))

        self.mounted = True

        self.reset_loss()
        #self.data["name"] = str(self)

        if self.writer is None:
            self._create_writer()

        # with torch.no_grad():
        #     log(2, "Generating model graph...")
        #     try:
        #         self.writer.add_graph(self, torch.rand(self.data["in_shape"]))
        #     except Exception as e:
        #         log("Warning", "Failed to generate model graph")


        self.to(DEVICE)
        log(3, f"Model mounted: {list(self.layers.keys())} to: {DEVICE}")

        return self.submodels.keys()


    def set_mode(self, mode:str, quiet=None):
        if quiet is None:
            if self.mode == mode:
                quiet=True
            else:
                quiet = False
        if not quiet:
            log(1, f"Model mode: {self.mode} -> {mode}")
        self.mode = mode
        return self.mode


    def __call__(self, x, **kwargs):
        return self.forward(x, **kwargs)


    def forward(self, x, submodel_name="mode"):
        return self._forward(x, submodel_name)

    def _forward(self, x, submodel_name="mode"):
        if not self.mounted:
            self._mount_submodels()
        if submodel_name is None: return None
        if submodel_name == "mode": submodel_name = self.mode

        if submodel_name == "all":
            for submodel in self.submodels.values():
                x = submodel(x)
        else:
            x = self.submodels[submodel_name](x)
        if x.isnan().any():
            raise ModelHasNans()
        return x

    def timestamp(self):
        if self.data.get("timestamp", None) is None:
            self.data["timestamp"] = datetime.datetime.now().strftime('%m-%d_%H-%M-%S')
        return self.data["timestamp"]

    def _create_writer(self):
        run_name = f"{self.name()}_{self.timestamp()}"
        log_dir = os.path.join("runs",  f"{self.__class__.__name__}", run_name)
        if self.dry or self.inference:
            log_dir = os.path.join(TEMP_FOLDER, log_dir)
        self.writer = SummaryWriter(log_dir=log_dir)
        self.data["log_dir"] = self.writer.log_dir
        self.data["run_name"] = run_name
        log(1, "Run Name:", self.data["run_name"])
        log(2, "Log dir:", self.data["log_dir"])
        self.write_data()

    def write_data(self):
        self.add_text("data", self.json())
        self.add_text("repr", repr(self))

    def reset_loss(self):
        self.running_loss["total"] = 0
        for c in self.running_loss.keys():
            self.running_loss[c] = 0
        self.batch_loss = {"current_n":0, "current_list":[], "cumulative":0, "n_batches": 0}


    def send_run(self, *args, **kwargs):
        if self.dry:
            return
        if self.writer is not None:
            try:
                folder = platform.node()
                #print(self.writer.__dict__)
                run_name = os.path.basename(self.writer.log_dir)
                log(1, "Run name:", run_name)
                file = os.path.join(self.writer.log_dir, os.listdir(self.writer.log_dir)[-1])
                self.writer.flush()
                return send_tensorboard_run(*args, folder=folder, run=run_name, file=file, **kwargs)
            except Exception as e:
                log("warning", "Error uploading run:", e)


    def write_loss(self):
        av_losses = {}
        log(1, "Writing losses...")
        log(2, "Run Name:", self.data["run_name"])
        for c, rl in self.running_loss.items():
            if c == "total":
                continue
            #print("  ", c)
            total = self.running_loss["total"]
            if isinstance(rl, torch.Tensor):
                rl = rl.item()
            #print(total, c, rl)

            if total == 0: continue
            else: av_loss = rl / total
            if self.writer is not None:
                log(2, f"Loss ({c}): {av_loss:.5f}")
                self.writer.add_scalar(f"loss/{c}", float(av_loss), self.data["epoch"])
            av_losses[c] = av_loss


        if self.data["batch_size"] != 0:
            if self.batch_loss["n_batches"] == 0: av_batch_loss = self.batch_loss["cumulative"]
            else: av_batch_loss = self.batch_loss["cumulative"] / self.batch_loss["n_batches"]
            if self.writer is not None:
                log(2, "Batch loss:", av_batch_loss)
                self.writer.add_scalar(f"loss/batch", float(av_batch_loss), self.data["epoch"])

        #self.add_hparams()

        return av_losses



    def set_epoch(self, epoch):
        self.data["epoch"] = epoch
        return self.data["epoch"]

    def leftover_batch(self):
        if self.data["batch_size"] != 0:
            if self.batch_loss["current_n"] != 0:
                log(2, f"Leftover backpropagation... ({self.batch_loss['current_n']})")
                self.loss(force_backpropagation=True)

    def add_epoch(self, add_histograms=True):
        self.leftover_batch()

        if (self.writer is not None) and add_histograms:
            for set_name, layers in self.layers.items():
                for layer_name, layer in layers.items():
                    try:
                        if hasattr(layer, "weight"):
                            self.writer.add_histogram(f"{set_name}/weight/{layer_name}", layer.weight, self.data["epoch"])
                        if hasattr(layer, "bias"):
                            self.writer.add_histogram(f"{set_name}/bias/{layer_name}", layer.bias,  self.data["epoch"])
                    except ValueError as e:
                        log("warning",layer,":", e)



        av_losses = self.write_loss()
        self.step_schedulers(running_loss=av_losses, scheduler_name="all", dry=self.data["epoch"] in (None, 0))
        self.reset_loss()
        if self.data["epoch"] is None: self.data["epoch"] = 1
        else: self.data["epoch"] += 1
        return self.data["epoch"]


    def run_name(self):
        if self.writer is None:
            self._create_writer()
        return self.data["run_name"]

    def name(self):
        return self.get_fname(self)

    def get_fname(self, add_epoch=False) -> str:
        if add_epoch and (self.data["epoch"] is not None):
            fname = f"{self.data['name']}_E{self.data['epoch']}"
        else:
            fname = f"{self.data['name']}"
        return fname


    def save(self, path=None, add_epoch=False, temp=False, best=False, allow_inference=False, timestamp=False):
        log(1, f"Saving model (TEMP={temp}, BEST={best})")
        if self.inference and not allow_inference:
            raise TryingToSaveInferenceModel()
        if path is None:
            folder = self.data["folder"]
            if timestamp:
                folder = os.path.join(folder, self.run_name())
            os.makedirs(folder, exist_ok=True)
            path = os.path.join(folder, self.get_fname(add_epoch=add_epoch))

        for name, submodel in self.submodels.items():
            if not path.endswith(".model.pt"):
                model_path = path + f".{name}.model.pt"
            else:
               model_path = model_path.replace(".model.pt", f".{name}.model.pt")
            if temp:
                model_path = model_path.replace(".model.pt", ".temp.model.pt")
            if best:
                model_path = model_path.replace(".model.pt", ".best.model.pt")
            if name == "default":
                self.data["path"] = model_path
            torch.save(submodel.state_dict(), model_path)
            if not temp and not best:
                temp_best = model_path.replace(".model.pt", ".temp.best.model.pt")
                if os.path.exists(temp_best):
                    shutil.copy(temp_best, model_path.replace(".model.pt", ".best.model.pt"))
        return self.export(path=path, add_epoch=add_epoch, temp=temp, best=best)


    def export(self, path=None, add_epoch=False, temp=False, best=False):
        log(1, f"Exporting model (TEMP={temp}, BEST={best})")

        if path is None:
            path = os.path.join(self.data["folder"], self.get_fname(add_epoch=add_epoch))
        if path.endswith(".model.pt"):
            data_path = path.replace(".model.pt", ".data.json")
        elif not path.endswith(".data.json"):
            data_path = path + ".data.json"
        else:
            data_path = path
        if temp and not ".temp" in path:
            data_path = data_path.replace(".data.json", ".temp.data.json")
        if best and not ".best" in path:
            data_path = data_path.replace(".data.json", ".best.data.json")

        json.dump(self.data, open(data_path, "w"), indent=4)
        if not temp and not best:
                temp_best = data_path.replace(".data.json", ".temp.best.data.json")
                if os.path.exists(temp_best):
                    shutil.copy(temp_best, data_path.replace(".data.json", ".best.data.json"))
        return data_path

    @classmethod
    def load(self, *args, **kwargs):
        raise NotImplementedError()


    def load(self, data_path=None, epoch=None, weights_only=False, temp=True, best=True):
        log(1, f"Loading model (weights_only={weights_only})")


        if data_path is None:
            base_path = os.path.join(self.data["folder"], self.get_fname(add_epoch=epoch))
            search_paths=[]
            if best:
                search_paths.append(base_path+".best.data.json")
                if temp:
                    search_paths.append(base_path+".temp.best.data.json")
            search_paths.append(base_path+".data.json")
            if temp:
                search_paths.append(base_path+".temp.data.json")

            for path in search_paths:
                if os.path.exists(path):
                    data_path = path
                    break
                log("warning", "Model not found at:", path)
        else:
            base_path = os.path.join(os.path.dirname(data_path), os.path.basename(data_path).split(".")[0])

        if data_path is None:
            raise ModelNotFound(base_path)
        elif not os.path.exists(data_path):
            raise ModelNotFound(data_path)



        raw_data = json.load(open(data_path, "r"))
        self.data = self.data | raw_data

        is_tmp = "temp" in data_path
        is_best = "best" in data_path


        log(2, "Model base_path:", base_path)
        if not self.mounted:
            self.mount()

        for name, submodel in self.submodels.items():
            log(2, "Loading submodel:", name)
            model_path = f"{base_path}.{name}"
            if is_tmp:
                model_path += ".temp"
            if is_best:
                model_path += ".best"
            model_path += ".model.pt"
            if not os.path.exists(model_path):
                log("warning", f"Weights fo submodel {name} not found: {model_path}")
            else:
                submodel.load_state_dict(torch.load(model_path, weights_only=weights_only, map_location=torch.device("cpu")))
        return self


    def add_map(self, dataset):
        self.data["label_to_index"] = dataset.data["label_to_index"]
        self.data["index_to_label"] = dataset.data["index_to_label"]
        if dataset.data.get("lab_count", False):
            self.data["lab_count"] = dataset.data["lab_count"]

        return self.data["label_to_index"], dataset.data["index_to_label"]

    def add_histogram(self, name, data):
        if self.writer is None:
            self._create_writer()
        if not(isinstance(data, np.ndarray) or isinstance(data, torch.Tensor)):
            data = np.array(data)
        self.writer.add_histogram(name, data,  self.data["epoch"])

    def log_hparams(self):
        self.add_hparams(self.data)

    def add_hparams(self, hparams=None, metrics=["default"]):
        return
        if hparams is None:
            hparams = self.data
        metrics = {f"loss/{m}":self.running_loss[m]/self.running_loss["total"] for m in metrics}
        hparams = {k:v for k, v in hparams.items() if type(v) in [int, float, str, bool, torch.Tensor]}
        self.writer.add_hparams(hparam_dict=hparams, metric_dict=metrics, global_step=self.data["epoch"])

    def add_protein(self, name, coords, colours):
        self.writer.add_mesh(name, coords, colours, global_step=self.data["epoch"])

    def add_text(self, name, text):
        if self.writer is None:
            self._create_writer()
        self.writer.add_text(name, text, global_step=self.data["epoch"])

    def test(self, dataset, re_load=False, temp=False):
        self.leftover_batch()

        log("header", "Model Validation")
        if re_load:
            log(1, f"reloading saved model: {self.data['path']}")

            self.load()
        dataset.test()
        log(2, "Dataset:", dataset)
        #print(json.dumps(dataset.splitted["test"], indent=4))
        # for e in dataset.splitted["test"].values():
        #     print(e)
        #     print()
        #     label = ""
        #     for n in range(e["length"]):
        #         label += dataset[n][1]
        #     print("\n"+label)
        #     exit()

        label_to_index = dataset.data["label_to_index"]
        index_to_label = dataset.data["index_to_label"]
        with (torch.no_grad()):
            correct = 0
            total = 0
            truths = []
            preds = []

            confusion = {k: {l:0 for l in label_to_index.keys()} for k in label_to_index.keys()}

            for n, item in enumerate(dataset):
                item.to(DEVICE)
                if not is_cluster:
                    print(f"\033]0;Testing {(total/len(dataset))*100:3.0f}%\a", end="\r")
                l = item.l

                if n == 0:
                    if type(l) in (list, tuple):
                        confusion = {
                            k: {"right": 0, "wrong": 0} for k in label_to_index.keys()
                        }

                out = self(item.t)
                total += 1
                if len(label_to_index) > 1:
                    if type(l) in (list, tuple):
                        #print(l)
                        truth_contact, truth_outer = l
                        truth_outer = truth_outer > 0.5
                        out_contact, out_outer = out
                        out_contact, out_outer = out_contact.item(), out_outer.item() > 0.5
                        #print("OUTER", truth_outer, out_outer, truth_outer == out_outer)
                        if n == 0:
                            confusion["outer"]["pred_inner"] = 0
                            confusion["outer"]["pred_outer"] = 0
                        if out_outer:
                            confusion["outer"]["pred_outer"] += 1
                        else:
                            confusion["outer"]["pred_inner"] += 1

                        if truth_outer == out_outer:
                            confusion["outer"]["right"] +=1
                            correct += 0.5
                        else:
                            confusion["outer"]["wrong"] += 1


                        #print("CONTACTABILITY", truth_contact, out_contact, abs(truth_contact - out_contact) <= 0.1)

                        if abs(truth_contact - out_contact) <= 0.1:
                            confusion["contactability"]["right"] += 1
                            correct += 0.5
                        else:
                            confusion["contactability"]["wrong"] += 1
                        #print(confusion)


                    else:
                        truth = label_to_index[l]

                        pred = out.argmax(dim=0)
                        p = index_to_label[pred.item()]
                        confusion[l][p] += 1
                        preds.append(p)
                        truths.append(l)

                        if not is_cluster:
                            print(f"{n:4d}/{len(dataset):4d} PRED: {pred.item()}, TRUTH: {truth}, CORRECT: {pred.item() == truth}", end="\r")
                        if pred == truth:
                            correct += 1
                else:
                    if abs(l-out.item()) <= 0.05:
                        correct += 1

        print()
        print(json.dumps(confusion, indent=4))

        self.writer.add_scalar(f"accuracy/total", (correct / total) * 100, self.data["epoch"])
        #self.writer.add_scalar(f"accuracy/dual/contactability", (confusion["contactability"]["right"] / total) * 100, self.data["epoch"])
        #self.writer.add_scalar(f"accuracy/dual/outer", (confusion["outer"]["right"] / total) * 100, self.data["epoch"])


        weighted_accuracy = sum([( v[k]/sum(v.values()) ) * ( 1-(truths.count(k) / len(truths)) ) for k, v in confusion.items()])/len(set(truths))
        self.writer.add_scalar(f"accuracy/weighted", weighted_accuracy * 100, self.data["epoch"])




        log(1, f"Results: EPOCH:{self.data['epoch']-1} correct={correct}, total={total}, accuracy={(correct / total) * 100:2.3f}%, weighted={weighted_accuracy * 100:2.3f}% ")

        if len(preds) > 0 and len(truths) > 0:
            try:
                from ..visualisation.plots import plot_confusion
                _, confusion_path = plot_confusion(preds, truths, title=f"{self.name()}", classes = label_to_index.keys())
                _, confusion_path = plot_confusion(preds, truths, title=f"{self.name()}.weighted", classes = label_to_index.keys())


                im = PIL.Image.open(confusion_path)
                im = torchvision.transforms.v2.functional.pil_to_tensor(im)
                self.writer.add_image(f"confusion", im, self.data["epoch"])
                del im
            except Exception as e:
                print(e)

        self.save(temp=temp)




    def _calculate_loss(self, *items, criterion_name:str="mode", weight=None, **kwargs) -> torch.Tensor|float:

        if criterion_name == "mode":
            criterions = [self.mode]

        elif criterion_name == "all":
            criterions = [n for n in self.criterions.keys()]
        else:
            criterions = [criterion_name]

        ll = None
        losses = []


        for n, criterion in enumerate(criterions):

            if criterion not in self.criterions: criterions[n] = "default"; criterion = "default"

            if len(items) == 2:
                output, item = items
                if isinstance(self.criterions[criterion], CustomLoss) or not isinstance(item, Item):
                    l = self.criterions[criterion](output, item)

                elif hasattr(item, "lt"):
                    print("LT", item.lt)
                    l = self.criterions[criterion](output, item.lt.to(DEVICE))
                elif item.l is not None:
                    #print("L", item.l)
                    try:
                        l = self.criterions[criterion](output, torch.Tensor([item.l]).to(DEVICE))
                    except:
                        print(item)
                        print(item.l)
                        print(item.__dict__)
                        raise
                else:
                    try:
                        l = self.criterions[criterion](output, torch.Tensor(item.t).to(DEVICE))
                    except:
                        print(item)
                        print(item.t)
                        print(item.__dict__)
                        raise
                if weight is not None:
                    weight = torch.tensor(weight).to(DEVICE)
                    l = l * weight
                losses.append(l)
            else:
                raise NotImplementedError("Batched loss is old and not tested")
                ll = self.criterions[criterion](*[i.to(DEVICE) for i in items], **kwargs)
                if type(ll) in (list, tuple):
                    losses.append(ll[0])
                else:
                    losses.append(ll)

        if len(losses) > 1:
            loss = torch.sum(losses)
        else:
            loss = losses[0]

        if self.data["batch_size"] != 0:
            self.batch_loss["current_n"] += 1
            self.batch_loss["current_list"].append(loss)


        self.running_loss["total"] += 1
        #print(criterions)
        for l, c in zip(losses, criterions):
            if not c in self.running_loss:
                self.running_loss[c] = 0
            self.running_loss[c] += l.item()
        return loss


    def _backpropagate(self, loss:torch.Tensor|None=None, zero_optims:str|None="mode", step="mode", force=False, retain_graph=False):
        if self.data["batch_size"] == 0:
            assert loss is not None
            loss.backward(retain_graph=retain_graph)
            self.step(step)
            self.zero_grad(zero_optims)
        else:
            #loss.backward(retain_graph=True)

            if self.batch_loss["current_n"] >= self.data["batch_size"] or force:
                batch_loss = torch.mean(torch.stack(self.batch_loss["current_list"]))
                print(f"Backpropagating ({batch_loss:5.4f})   ", end="\r")

                batch_loss.backward(retain_graph=retain_graph)

                self.batch_loss["n_batches"] += 1
                self.batch_loss["cumulative"] += batch_loss.item()

                self.batch_loss["current_n"] = 0
                self.batch_loss["current_list"] = []
                self.step(step)
                self.zero_grad(zero_optims)
        return loss



    def raw_loss(self, *inputs, criterion_name:str="mode", backwards:bool=True, zero_optims:str|None="mode", step="mode", force_backpropagation=False, retain_graph=False, weight=None, **kwargs):
        loss = self._calculate_loss(*inputs, criterion_name=criterion_name, weight=weight, **kwargs)
        loss = self._backpropagate(loss=loss, zero_optims=zero_optims, step=step, force=force_backpropagation, retain_graph=retain_graph)
        return loss



    def loss(self, output:torch.Tensor|None=None, item:Item|torch.Tensor|None=None, criterion_name:str="mode", backwards:bool=True, zero_optims:str|None="mode", step="mode", force_backpropagation=False, retain_graph=False, weight=None) -> torch.Tensor|float:

        if (output is not None) and (item is not None):
            loss = self._calculate_loss(output, item, criterion_name=criterion_name, weight=weight)
        else: loss = None
        loss = self._backpropagate(loss=loss, zero_optims=zero_optims, step=step, force=force_backpropagation, retain_graph=retain_graph)

        return loss



    def step_schedulers(self, scheduler_name:str|None="mode", running_loss=None, dry=False) -> bool:
        if scheduler_name is None: return False
        if scheduler_name == "mode": scheduler_name = self.mode
        if scheduler_name not in self._schedulers and scheduler_name not in ["mode", "all"]: scheduler_name = "default"


        if running_loss is None:
            running_loss = self.running_loss.get("default", 0.5)

        if scheduler_name == "all":
            schedulers = self._schedulers
        else:
            schedulers = {scheduler_name:self._schedulers[scheduler_name]}

        #print(schedulers)

        if len(schedulers) > 0:
            log(1, f"Stepping schedulers... ({scheduler_name}) dry={dry}")

            for name, scheduler in schedulers.items():
                if scheduler is not None:
                    lrs = scheduler
                    self.writer.add_scalar(f"learning_rate/{name}", torch.Tensor(lrs.current()), self.data["epoch"])
                    if not dry:
                        lrs.step(running_loss.get(name, 0.5))
                    log(2, f"{name}: {lrs.last()[0]:.3e} -> {lrs.current()[0]:.3e}")

        return True


    def step(self, optimizer_name:str|None="mode") -> bool:
        if optimizer_name is None: return False
        if optimizer_name == "mode": optimizer_name = self.mode
        if optimizer_name not in self._optimisers and optimizer_name not in ["mode", "all"]: optimizer_name = "default"


        if optimizer_name == "all":
            for optimizer in self._optimisers.values():
                optimizer.step()
        else:
            #[[print(p, pp.grad) for pp in p.parameters()] for p in self.submodels.values()]
            self._optimisers[optimizer_name].step()
        return True


    def zero_grad(self, optimizer_name:str|None="mode", set_to_none=True) -> bool:
        if optimizer_name is None: return False
        if optimizer_name == "mode": optimizer_name = self.mode
        if optimizer_name not in self._optimisers and optimizer_name not in ["mode", "all"]: optimizer_name = "default"

        if optimizer_name == "all":
            for optimizer in self._optimisers.values():
                optimizer.zero_grad(set_to_none=set_to_none)
        else:
            self._optimisers[optimizer_name].zero_grad(set_to_none=set_to_none)
        return True
