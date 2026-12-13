import os
import torch
import glob
import random
from torch.utils.data import Dataset, DataLoader, Subset
from sklearn.model_selection import KFold

class MyDataSet(Dataset):
    # collect all the data
    def __init__(self, data_dict, select_tasks, fasta_dir=None):
        self.fasta_file_path = fasta_dir
        self.data_dict = data_dict
        self.data_group = self._group_data(data_dict)
        self.label_name, self.select_tasks_by_order = self._register_label(select_tasks)
    def __len__(self):
        return len(self.data_group)

    def __getitem__(self, idx):
        if self.fasta_file_path is None:
            raise ValueError("fasta_dir is required")
        def label_tokenize_ss(label):
            # encode the label
            # define the vocabulary
            verb_set = {'C': 0, 'T': 1, 'B': 2, 'E': 3, 'G': 4, 'I': 5, 'H': 6, 'S': 7}
            return torch.LongTensor([verb_set[ele] for ele in label])

        def label_tokenize_disorder(label):
            verb_set = {'-': 0, 'F': 0, 'S': 1, 'T': 1, 'D': 1, '0': 0, '1': 1}
            return torch.LongTensor([verb_set[ele] for ele in label])
        def label_norm(label, max_num, min_num):
            return (label - min_num) / (max_num - min_num)

        files = self.data_group[idx]
        idents_files = []
        features_files = []
        label_files = []

        tasks_number = len(self.select_tasks_by_order)
        for file in files:
            data = torch.load(file)
            idents_files.append(data['identifier'])
            
            name = data['identifier']
            fasta_file = os.path.join(self.fasta_file_path, f'{name}.fasta')
            with open(fasta_file, 'r') as f:
                lines = f.readlines()
                ss = lines[2].strip()
                rsa = torch.FloatTensor([float(ele) for ele in lines[3].strip().split(',') if ele.strip() != ''])
                disorder = lines[4].strip()
                domain = torch.FloatTensor([int(ele) for ele in lines[5].strip() if ele.strip() !=''])
                bind = torch.FloatTensor([int(ele) for ele in lines[6].strip() if ele.strip() != '']) 
            features_files.append(data['representations'][36])
            # feature shape = (protein sequence len, 2560)
            label = - torch.ones([data['representations'][36].shape[0], tasks_number])
            
            # intersection_list = [task for task in self.select_tasks_by_order if task in data.keys()]
            for key in self.select_tasks_by_order:
                # add new data type here
                if key == 'ss' and ss:
                    # assert len(data[key]) == seq_len, f"{name}, seq_len: {seq_len} = ss_seq: {len(data[key])}"
                    label[:, self.select_tasks_by_order.index(key)] = label_tokenize_ss(ss)
                elif key == 'rsa' and rsa.numel() != 0:
                    label[:, self.select_tasks_by_order.index(key)] = rsa
                elif key == 'disorder' and disorder:
                    
                    assert label.shape[0] == len(label_tokenize_disorder(disorder)), f"name:{data['identifier']}--{label.shape[0]}vs{len(label_tokenize_disorder(disorder))}vs{len(disorder)}"
                    label[:, self.select_tasks_by_order.index(key)] = label_tokenize_disorder(disorder)
                elif key == 'domain' and domain.numel() != 0:
                    label[:, self.select_tasks_by_order.index(key)] = domain.long()


            label_files.append(label)
        # re-form the features as one new feature, and the labels as one label
        # features shape is (len, 2560)
        # labels shape is (len, task number)
        features = torch.cat(features_files, dim=0)
        labels = torch.cat(label_files, dim=0)

        return idx, features, labels, name

    def _glob_and_shuffle_pt_files(self, data_path):
        # got all the pt file's full path
        pt_files = sorted(glob.glob(os.path.join(data_path, '*.pt')))

        # shuffle the list
        # random.shuffle(pt_files)
        
        return pt_files

    def _group_data(self, data_dict):
        """Keep exactly one protein per dataset item.

        Zipping different directories by file position can concatenate unrelated
        proteins and loses a trustworthy protein ID, so it is not valid for
        protein-level cross-validation.
        """
        return [
            (file,)
            for data_path in data_dict.values()
            for file in self._glob_and_shuffle_pt_files(data_path)
        ]

    def _register_label(self, select_tasks):
        label_name = []
        select_tasks_order = []

        files = self.data_group[0]
        for file in files:
            data = torch.load(file)
            for key in data.keys():
                if key != 'identifier' and key != 'representations':
                    if key not in label_name:
                        label_name.append(key)
                        if key in select_tasks:
                            select_tasks_order.append(key)

        # return label_name, select_tasks_order
        return label_name, select_tasks
    
    def get_task(self):
        return self.select_tasks_by_order

    def get_labels(self):
        return self.label_name

    @staticmethod
    def collect_fn(batch):
        """Collate fixed-width residue samples without sequence padding."""
        protein_ids, features, labels, residue_indices = map(list, zip(*batch))
        return protein_ids, torch.stack(features), torch.stack(labels), torch.tensor(residue_indices)


class ResidueDataset(Dataset):
    """Residue view constructed only after a protein-level split."""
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
    n_splits = 2
    batch_size = 2
    num_workers = 1
    task_dict = {
        'dataset1': data_path1,
    }
    select_tasks = ['disorder']
    myDataSet = MyDataSet(task_dict, select_tasks=select_tasks)
    skf = KFold(n_splits=n_splits, shuffle=True)
    for fold, (train_index, val_index) in enumerate(skf.split(myDataSet), 1):
        train_set = Subset(myDataSet, train_index)
        val_set = Subset(myDataSet, val_index)
        train_loader = DataLoader(train_set, batch_size=batch_size, shuffle=True, collate_fn=MyDataSet.collect_fn,
                                  num_workers=num_workers)
        val_loader = DataLoader(val_set, batch_size=batch_size, shuffle=False, collate_fn=MyDataSet.collect_fn,
                                num_workers=num_workers)

        for step, (features, labels) in enumerate(train_loader, 1):
            print(features.shape)
            print(labels.shape)
            break
