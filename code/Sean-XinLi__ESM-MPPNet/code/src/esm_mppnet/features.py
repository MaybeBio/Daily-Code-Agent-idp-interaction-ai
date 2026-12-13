#!/usr/bin/env python3 -u

import argparse
import pathlib
import torch

from esm import FastaBatchedDataset, pretrained, MSATransformer



def create_parser():

    parser = argparse.ArgumentParser(
        description="Extract ESM2 representations"
    )


    parser.add_argument(
        "model_location",
        type=str
    )


    parser.add_argument(
        "fasta_file",
        type=pathlib.Path
    )


    parser.add_argument(
        "output_dir",
        type=pathlib.Path
    )


    parser.add_argument(
        "--toks_per_batch",
        type=int,
        default=4096
    )


    parser.add_argument(
        "--repr_layers",
        type=int,
        default=[-1],
        nargs="+"
    )


    parser.add_argument(
        "--include",
        type=str,
        nargs="+",
        choices=[
            "mean",
            "per_tok",
            "bos",
            "contacts"
        ],
        required=True
    )


    parser.add_argument(
        "--truncation_seq_length",
        type=int,
        default=1022
    )


    parser.add_argument(
        "--nogpu",
        action="store_true"
    )


    return parser



# ======================================================
# Read fasta with optional annotation
# ======================================================

def read_fasta_annotation(fasta_file):

    """
    Support:

    Format 1:
    >ID
    sequence


    Format 2:
    >ID
    sequence
    ss
    rsa
    disorder
    domain
    bind

    """


    # Sidecar annotation files use fixed line positions. Empty lines represent
    # missing tasks, so filtering them would silently shift every later label.
    with open(fasta_file, "r", encoding="utf-8") as f:
        lines = [line.strip() for line in f.readlines()]
    if len(lines) < 2 or not lines[0].startswith(">"):
        raise ValueError(f"Invalid annotated FASTA sidecar: {fasta_file}")
    identifier = lines[0][1:]
    seq = lines[1]
    annotation = {}
    remaining = lines[2:]


    if len(remaining) >= 1 and remaining[0]:
        annotation["ss"] = remaining[0]


    if len(remaining) >= 2 and remaining[1]:
        annotation["rsa"] = remaining[1]


    if len(remaining) >= 3 and remaining[2]:
        annotation["disorder"] = remaining[2]


    if len(remaining) >= 4 and remaining[3]:
        annotation["domain"] = remaining[3]


    if len(remaining) >= 5 and remaining[4]:
        annotation["bind"] = remaining[4]


    return identifier, seq, annotation



# ======================================================
# Convert annotation to tensor
# ======================================================


def convert_annotation(annotation):

    result={}


    if "ss" in annotation:

        result["ss"] = annotation["ss"]



    if "rsa" in annotation:

        try:

            result["rsa"] = torch.FloatTensor(
                [
                    float(x)
                    for x in annotation["rsa"].split(",")
                ]
            )

        except ValueError:
            pass



    if "disorder" in annotation:

        result["disorder"] = annotation["disorder"]



    if "domain" in annotation:


        if annotation["domain"] != "":

            result["domain"] = torch.FloatTensor(
                [
                    float(x)
                    for x in annotation["domain"]
                ]
            )


    if "bind" in annotation:


        if annotation["bind"] != "":

            result["bind"] = torch.FloatTensor(
                [
                    float(x)
                    for x in annotation["bind"]
                ]
            )


    return result



# ======================================================
# Main ESM extraction
# ======================================================


def run(args):


    model, alphabet = pretrained.load_model_and_alphabet(
        args.model_location
    )


    model.eval()


    if isinstance(model, MSATransformer):

        raise ValueError(
            "MSA Transformer not supported"
        )



    if torch.cuda.is_available() and not args.nogpu:

        model = model.cuda()

        print(
            "Transferred model to GPU"
        )



    dataset = FastaBatchedDataset.from_file(
        args.fasta_file
    )


    batches = dataset.get_batch_indices(
        args.toks_per_batch,
        extra_toks_per_seq=1
    )


    data_loader = torch.utils.data.DataLoader(
        dataset,
        collate_fn=alphabet.get_batch_converter(
            args.truncation_seq_length
        ),
        batch_sampler=batches
    )



    print(
        f"Read {args.fasta_file} with {len(dataset)} sequences"
    )



    args.output_dir.mkdir(
        parents=True,
        exist_ok=True
    )



    return_contacts = (
        "contacts" in args.include
    )



    assert all(
        -(model.num_layers+1)
        <= i
        <= model.num_layers
        for i in args.repr_layers
    )



    repr_layers=[
        (i + model.num_layers + 1)
        %
        (model.num_layers+1)
        for i in args.repr_layers
    ]



    with torch.no_grad():


        for batch_idx, (labels,strs,toks) in enumerate(data_loader):


            print(
                f"Processing {batch_idx+1}/{len(batches)}"
            )


            if torch.cuda.is_available() and not args.nogpu:

                toks=toks.cuda()



            out=model(
                toks,
                repr_layers=repr_layers,
                return_contacts=return_contacts
            )



            representations={

                layer:t.cpu()

                for layer,t
                in out["representations"].items()

            }



            if return_contacts:

                contacts=out["contacts"].cpu()



            for i,label in enumerate(labels):


                output_file = (
                    args.output_dir
                    /
                    f"{label}.pt"
                )



                result={

                    "identifier":label

                }



                truncate_len=min(
                    args.truncation_seq_length,
                    len(strs[i])
                )



                if "per_tok" in args.include:


                    result["representations"]={

                        layer:
                        t[i,1:truncate_len+1].clone()

                        for layer,t
                        in representations.items()

                    }




                if "mean" in args.include:


                    result["mean_representations"]={

                        layer:
                        t[i,1:truncate_len+1]
                        .mean(0)
                        .clone()

                        for layer,t
                        in representations.items()

                    }




                if "bos" in args.include:


                    result["bos_representations"]={

                        layer:
                        t[i,0].clone()

                        for layer,t
                        in representations.items()

                    }




                if return_contacts:


                    result["contacts"] = contacts[
                        i,
                        :truncate_len,
                        :truncate_len
                    ].clone()



                # ==========================
                # optional annotation
                # ==========================

                fasta_file = (
                    args.fasta_file.parent
                    /
                    f"{label}.fasta"
                )


                if fasta_file.exists():


                    _,_,annotation = read_fasta_annotation(
                        fasta_file
                    )


                    result.update(
                        convert_annotation(annotation)
                    )



                torch.save(
                    result,
                    output_file
                )



def main():

    parser=create_parser()

    args=parser.parse_args()

    run(args)



if __name__=="__main__":

    main()
