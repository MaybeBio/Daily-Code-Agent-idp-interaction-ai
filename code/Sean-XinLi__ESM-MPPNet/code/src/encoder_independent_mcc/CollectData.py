import os
import torch
import glob
from torch.utils.data import Dataset, DataLoader, Subset
from sklearn.model_selection import KFold
from sklearn.preprocessing import label_binarize


class MyDataSet(Dataset):
    # collect all the data
    def __init__(self, data_dir, label_name='ss', fasta_dir=None):
        self.fasta_file_path = fasta_dir
        self.data_dir = data_dir
        self.label_name = label_name
        self._glob_pt_files()

    def __len__(self):
        return len(self.pt_files)

    def __getitem__(self, idx):
        if self.fasta_file_path is None:
            raise ValueError("fasta_dir is required")
        def label_tokenize_ss(label):
            # encode the label
            # define the vocabulary
            verb_set = {'C': 0, 'T': 1, 'B': 2, 'E': 3, 'G': 4, 'I': 5, 'H': 6, 'S': 7}
            # verb_set = {'C': 0, 'T': 1, 'B': 2, 'E': 2, 'G': 3, 'I': 3, 'H': 3, 'S': 1}
            # verb_set = {'C': 0, 'T': 1, 'B': 1, 'E': 1, 'G': 1, 'I': 1, 'H': 1, 'S': 1}
            d = torch.LongTensor([verb_set[ele] for ele in label])
            return d
            # label_bin = label_binarize(d, classes=[0, 1, 2, 3, 4, 5, 6, 7])
            # return torch.from_numpy(label_bin)

        def label_tokenize_disorder(label):
            verb_set = {'-': 0, 'F': 0, 'S': 1, 'T': 1, 'D': 1, '0': 0, '1': 1}
            d = torch.LongTensor([verb_set[ele] for ele in label])
            return d

        def label_norm(label, max_num, min_num):
            return (label - min_num) / (max_num - min_num)

        file = self.pt_files[idx]

        data = torch.load(file)
        ident = data['identifier']
        fasta_file = os.path.join(self.fasta_file_path, f'{ident}.fasta')
        with open(fasta_file, 'r') as f:
            lines = f.readlines()
            ss = lines[2].strip()
            rsa = torch.FloatTensor([float(ele) for ele in lines[3].strip().split(',') if ele.strip() != ''])
            disorder = lines[4].strip()
            domain = torch.FloatTensor([int(ele) for ele in lines[5].strip() if ele.strip() !=''])
            bind = torch.FloatTensor([int(ele) for ele in lines[6].strip() if ele.strip() != ''])
        feature = data['representations'][36]
        if self.label_name == 'ss' and ss:
            label = label_tokenize_ss(ss)
            
        elif self.label_name == 'rsa'and rsa.numel()!=0:
            # label = data['rsa']
            # normalize the labels
            label = rsa
        elif self.label_name == 'disorder' and disorder:

            label = label_tokenize_disorder(disorder)

        elif self.label_name == 'domain' and domain.numel() != 0:
            label = domain.long()

        elif self.label_name == 'bind'and bind.numel() != 0:
            label = bind.long()
        else:
            label = -torch.ones(feature.shape[0])
            label = label.long()
        return idx, feature, label, ident

    def _glob_pt_files(self):
        # got all the pt file's full path
        self.pt_files = sorted(glob.glob(os.path.join(self.data_dir, '*.pt')))


    @staticmethod
    def collect_fn(batch):
        """Collate fixed-width residue samples without sequence padding."""
        protein_ids, features, labels, residue_indices = map(list, zip(*batch))
        return protein_ids, torch.stack(features), torch.stack(labels), torch.tensor(residue_indices)


class ResidueDataset(Dataset):
    """A residue-level view over an already protein-split dataset.

    Build this *after* creating a protein-level Subset.  The offset table maps a
    residue index back to its protein and never combines proteins across splits.
    """
    def __init__(self, protein_dataset):
        self.protein_dataset = protein_dataset
        feature_parts = []
        label_parts = []
        self.sample_protein_ids = []
        self.residue_indices = []
        self.protein_ids = set()
        for protein_index in range(len(protein_dataset)):
            _, features, labels, protein_id = protein_dataset[protein_index]
            if features.shape[0] != labels.shape[0]:
                raise ValueError(f"{protein_id}: feature/label length mismatch")
            protein_id = str(protein_id)
            if protein_id in self.protein_ids:
                raise ValueError(f"duplicate protein in split: {protein_id}")
            self.protein_ids.add(protein_id)
            feature_parts.append(features)
            label_parts.append(labels)
            self.sample_protein_ids.extend([protein_id] * features.shape[0])
            self.residue_indices.extend(range(features.shape[0]))
        if not feature_parts:
            raise ValueError("protein split contains no residues")
        self.features = torch.cat(feature_parts, dim=0)
        self.labels = torch.cat(label_parts, dim=0)

    def __len__(self):
        return self.features.shape[0]

    def __getitem__(self, index):
        return (self.sample_protein_ids[index], self.features[index], self.labels[index],
                self.residue_indices[index])

    collect_fn = staticmethod(MyDataSet.collect_fn)


if __name__ == '__main__':
    n_splits = 5
    batch_size = 1
    num_workers = 1

    myDataSet = MyDataSet(data_path, label_name="disorder")
    skf = KFold(n_splits=n_splits, shuffle=True)
    for fold, (train_index, val_index) in enumerate(skf.split(myDataSet), 1):
        train_set = Subset(myDataSet, train_index)
        val_set = Subset(myDataSet, val_index)
        train_loader = DataLoader(train_set, batch_size=batch_size, shuffle=True, collate_fn=MyDataSet.collect_fn,
                                  num_workers=num_workers)
        val_loader = DataLoader(val_set, batch_size=batch_size, shuffle=False, collate_fn=MyDataSet.collect_fn,
                                num_workers=num_workers)
        for step, (idents, features, labels) in enumerate(train_loader, 1):
            print(idents)
            print(labels)
            print(all([ele in ['-','T','D'] for ele in labels]))
            print("======")
        
        for step, (idents, features, labels) in enumerate(val_loader, 1):
            print(idents)
            print(labels)
            print(all([ele in ['-','T','D'] for ele in labels]))
            print("=======")
