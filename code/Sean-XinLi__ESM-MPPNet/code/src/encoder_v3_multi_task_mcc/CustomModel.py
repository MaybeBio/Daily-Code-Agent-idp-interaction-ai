import torch
from torch.nn import Identity, Module, Linear, TransformerEncoderLayer, TransformerEncoder, ReLU, LayerNorm, MSELoss, Dropout, CrossEntropyLoss
from torch.nn.functional import softmax
import torchvision.ops as ops
from collections import OrderedDict

class Generator(Module):
    def __init__(self, d_model, output_size):
        # d_model is the input embedding weight which is 2560
        # vocab_size is 8 classes of ss
        # label_name : 'ss' : models for secondary structure;
        # 'rsa' : models for relative solvent accessibility;
        # 'disorder': models for instrinsic disorder
        super(Generator, self).__init__()
        self.vocab_size = output_size
        # initialize the linear layer
        self.project = Linear(d_model, self.vocab_size)

    def forward(self, x):
        # just let the input go through a simple one Layer
        # for multi-classification, no need to do the softmax, because cross entropy will do that
        # shape of the MLP is (batch_size,max_len,vocab_size)
        # need to switch the second and third dimension
        # because the second argument of the cross entropy is vocab_size or classes number
        out = self.project(x)
        # out = torch.transpose(out, 1, 2)
        # if out.shape[1] == 1:
        #     out = out.squeeze(dim=1)
        # now the shape of output is (batch_size,vocab_size, max_len)
        return out


class TransformerLayer(Module):
    def __init__(self, select_tasks, d_model, nhead, d_ff, num_layers, dropout):
        super(TransformerLayer, self).__init__()
        # for regression task, we provide two method: one is MSE, one is CERegressionLoss, the output size is different
        # for MSE
        output_size = 1
        # for CERegressionLoss
        # output_size = 2
        self.encoder_layer = TransformerEncoderLayer(d_model, nhead, d_ff, dropout, batch_first=True)
        self.encoder = TransformerEncoder(self.encoder_layer, num_layers)
        self.one_layer = Linear(d_model, d_ff)

        self.gen_ss = Generator(d_ff, output_size=8)
        self.gen_rsa = Generator(d_ff, output_size=output_size)
        self.gen_disorder = Generator(d_ff, output_size=2)
        self.gen_domain = Generator(d_ff, output_size=2)
        self.gen_bind = Generator(d_ff, output_size=2)


        self.select_tasks = select_tasks
        if torch.cuda.is_available():
            self.encoder = self.encoder.cuda()
            self.one_layer = self.one_layer.cuda()
            self.gen_ss = self.gen_ss.cuda()
            self.gen_rsa = self.gen_rsa.cuda()
            self.gen_disorder = self.gen_disorder.cuda()
            self.gen_domain = self.gen_domain.cuda()
            self.gen_bind = self.gen_bind.cuda()

        # register generator for each task


        self.gen_dict = OrderedDict()
        if 'ss' in select_tasks:
            self.gen_dict['ss'] = self.gen_ss
        if 'rsa' in select_tasks:
            self.gen_dict['rsa'] = self.gen_rsa
        if 'disorder' in select_tasks:
            self.gen_dict['disorder'] = self.gen_disorder

        if 'domain' in select_tasks:
            self.gen_dict['domain'] = self.gen_domain

        if 'bind' in select_tasks:
            self.gen_dict['bind'] = self.gen_bind

    def encode(self, x):
        return self.encoder(x)

    def forward(self, source, tasks=None):
        # source is input
        batch, seq, feature_dimension = source.shape
        out = self.encode(source)
        out = self.one_layer(out)
        out = out.reshape(batch*seq,feature_dimension)
        if tasks is None:

            return [self.gen_dict[task](out) for task in self.select_tasks]
        else:
            return [self.gen_dict[task](out) for task in tasks if task in self.select_tasks]



class FocalLoss_with_ignore(Module):
    def __init__(self, weight=1, reduction='mean', gamma=0, ignore_index=None):
        super(FocalLoss_with_ignore, self).__init__()
        self.weight = weight
        self.reduction = reduction
        self.gamma = gamma
        self.ignore_index = ignore_index
        self.ce = CrossEntropyLoss(ignore_index=ignore_index, reduction='none')
        if torch.cuda.is_available():
            self.ce = self.ce.cuda()
            if torch.is_tensor(self.weight):
                self.weight = self.weight.cuda()

    def forward(self, input, target):
        log_p = self.ce(input, target)
        if self.ignore_index is not None:
            mask = (target != self.ignore_index)
            log_p = log_p[mask]
            target = target[mask]
            assert log_p.shape == target.shape
        else:
            log_p = log_p.flatten()
            target = target.flatten()

        p = torch.exp(-log_p)
        if torch.is_tensor(self.weight):
            assert self.weight.dim() == 1
            selected_weights = self.weight[target]
        else:
            selected_weights = self.weight
        loss = selected_weights * (1 - p) ** self.gamma * log_p
        if self.reduction == 'none':
            return loss
        elif self.reduction == 'mean':
            return loss.mean()
        elif self.reduction == 'sum':
            return loss.sum()

class MSELoss_with_ignore(MSELoss):
    def __init__(self, ignore_index=None):
        super(MSELoss_with_ignore, self).__init__()
        self.ignore_index = ignore_index

    def forward(self, input, target):
        if self.ignore_index is None:
            return super(MSELoss_with_ignore, self).forward(input, target)
        else:
            assert input.shape == target.shape, f'input.shape:{input.shape}-targe.shape:{target.shape}'

            # False mean the value need be mask
            mask = (target != self.ignore_index)
            input = input[mask]
            target = target[mask]
            assert input.shape == target.shape
            return super(MSELoss_with_ignore, self).forward(input, target)


def make_model(select_tasks, d_model=2560, d_ff=None, nhead=None, num_layers=None, dropout=None):
    '''

    Args:
        d_model:  the input embedding size which is 2560
        label_name: ss(secondary structure), rsa(relative solvent accessibility), disorder(intrinsic disorder)
        d_ff: dimension of feed forward layer(hidden layer)
        nhead: how many head about multi head attention mechanism
        num_layers: the number of sub-encoder-layers in the encoder
        dropout: the dropout value

    Returns: models

    '''
    if not isinstance(d_model, int):
        d_model = 2560
    if not isinstance(d_ff, int):
        d_ff = 2560
    if not isinstance(nhead, int):
        nhead = 8
    if not isinstance(num_layers, int):
        num_layers = 1
    if not isinstance(dropout, float):
        dropout = 0.1
    model = TransformerLayer(select_tasks, d_model, nhead, d_ff, num_layers, dropout)

    return model


def CERegressionLoss(predictions, labels, ignore_index=-100):
    '''
    this function is to calculate the regression loss in handling binary classification with cross entropy.
    it requires the input classes number equal 2,
    the exponential value of input first line will be the prediction result,
    it should be noticed when you evaluate some scores


    Args:
        predictions: input, shape: [batch_size, classes number = 2, max_len]
        labels: ground true, shape: [batch_size, max_len]
        ignore_index: ignore the label value,
                      like set ignore_index=-100, if labels have element equal -100, it won't be calculated

    Returns:
        average loss

    '''
    # record the ignore index, []
    record = (labels != ignore_index).byte()

    # count the total element
    ele = torch.sum(record).item()

    # these two line will be like the way in nn.CrossEntropyLoss
    # go thought softmax first, dim=1 means sum up all the element in one column equal 1
    # then go though log function, Maintaining monotony while increasing differences
    soft_output = softmax(predictions, dim=1)
    log_output = torch.log(soft_output)

    # append a line that all the elements is 1 for each label
    labels_extend = torch.stack((labels, torch.ones_like(labels)), dim=1)

    # if the element in label is set to ignore , all the element of corresponding index in label_extend should be 0
    mask = record.unsqueeze(dim=1).expand_as(labels_extend)
    labels_extend = labels_extend * mask

    loss = - torch.sum(torch.mul(log_output, labels_extend))
    return loss / ele

class OneLayer(Module):
    def __init__(self, d_model, hidden_layer,dropout):
        super(OneLayer, self).__init__()
        self.fc1 = Linear(d_model, hidden_layer)
        self.layer_norm1 = LayerNorm(hidden_layer)
        self.relu = ReLU()
        self.dropout = Dropout(p=dropout)

    def forward(self, x):
        out = self.fc1(x)
        out = self.dropout(out)
        # out = self.layer_norm1(out)
        out = self.relu(out)
        return out


class LastLayer(Module):
    def __init__(self, hidden_layer, output_size):
        super(LastLayer, self).__init__()
        self.project = Linear(hidden_layer, output_size)

    def forward(self, x):
        out = self.project(x)
        return out


class MLP_multi_task(Module):
    def __init__(self, select_tasks, d_model, hidden_layer, dropout):
        super(MLP_multi_task, self).__init__()
        self.encoder = OneLayer(d_model, hidden_layer, dropout)

        self.select_tasks = select_tasks
        self.gen_ss = LastLayer(hidden_layer, output_size=8)
        self.gen_rsa = LastLayer(hidden_layer, output_size=1)
        self.gen_dis = LastLayer(hidden_layer, output_size=2)
        self.gen_domain = LastLayer(hidden_layer, output_size=2)
        self.gen_bind = LastLayer(hidden_layer, output_size=2)
        # register generator for each task
        self.gen_dict = {
            'ss': self.gen_ss,
            'rsa': self.gen_rsa,
            'disorder': self.gen_dis,
            'domain': self.gen_domain,
            'bind': self.gen_bind
        }
        if torch.cuda.is_available():
            for task, gen in self.gen_dict.items():
                self.gen_dict[task] = gen.cuda()

    def forward(self, source, tasks=None):
        # source is input
        if source.ndim != 2:
            raise ValueError(f"residue MLP expects [batch, embedding_dim], got {tuple(source.shape)}")
        out = self.encoder(source)
        if tasks is None:

            return [self.gen_dict[task](out) for task in self.select_tasks]
        else:
            return [self.gen_dict[task](out) for task in tasks if task in self.select_tasks]


def make_model2(select_tasks, d_model=2560, d_ff=None, nhead=None, num_layers=None, dropout=None):
    '''

    Args:
        d_model:  the input embedding size which is 2560
        label_name: ss(secondary structure), rsa(relative solvent accessibility), disorder(intrinsic disorder)
        d_ff: dimension of feed forward layer(hidden layer)
        nhead: how many head about multi head attention mechanism
        num_layers: the number of sub-encoder-layers in the encoder
        dropout: the dropout value

    Returns: models

    '''
    if not isinstance(d_model, int):
        d_model = 2560
    if not isinstance(d_ff, int):
        d_ff = 2560
    if not isinstance(nhead, int):
        nhead = 8
    if not isinstance(num_layers, int):
        num_layers = 1
    if not isinstance(dropout, float):
        dropout = 0.1
    print(d_ff)
    model = MLP_multi_task(select_tasks, d_model, d_ff, dropout)

    return model


class CustomMLP(Module):
    def __init__(self, select_tasks, d_model, hidden_layer, dropout, encoder_activation=True):
        super(CustomMLP, self).__init__()
        # for regression task, we provide two method: one is MSE, one is CERegressionLoss, the output size is different
        # for MSE
        output_size = 1
        # for CERegressionLoss
        # output_size = 2
        self.encoder = ops.MLP(in_channels=d_model, hidden_channels=hidden_layer, inplace=False, dropout=dropout)
        # ReLU on the shared representation before the task heads. It has no
        # parameters, so checkpoints trained without it still load; the flag is
        # recorded in checkpoint metadata as ``encoder_activation``.
        self.encoder_activation = ReLU() if encoder_activation else Identity()

        self.gen_ss = Generator(hidden_layer[-1], output_size=8)
        self.gen_rsa = Generator(hidden_layer[-1], output_size=output_size)
        self.gen_disorder = Generator(hidden_layer[-1], output_size=2)
        self.gen_domain = Generator(hidden_layer[-1], output_size=2)
        self.gen_bind = Generator(hidden_layer[-1], output_size=2)

        self.select_tasks = select_tasks
        # register generator for each task
        self.gen_dict = OrderedDict()
        if 'ss' in select_tasks:
            self.gen_dict['ss'] = self.gen_ss
        if 'rsa' in select_tasks:
            self.gen_dict['rsa'] = self.gen_rsa
        if 'disorder' in select_tasks:
            self.gen_dict['disorder'] = self.gen_disorder
        if 'domain' in select_tasks:
            self.gen_dict['domain'] = self.gen_domain
        if 'bind' in select_tasks:
            self.gen_dict['bind'] = self.gen_bind
        # Device placement belongs to the caller. Implicit CUDA placement here
        # made ``--device cpu`` impossible on CUDA hosts and complicated loading.

    def forward(self, source, tasks=None):
        # source is input
        if source.ndim != 2:
            raise ValueError(f"residue MLP expects [batch, embedding_dim], got {tuple(source.shape)}")
        out = self.encoder(source)
        out = self.encoder_activation(out)
        if tasks is None:

            return [self.gen_dict[task](out) for task in self.select_tasks]
        else:
            return [self.gen_dict[task](out) for task in tasks if task in self.select_tasks]

def make_model3(select_tasks, d_model=2560, hidden_layer=[640,160], d_ff=None, nhead=None, num_layers=None, dropout=None, encoder_activation=True):
    '''

    Args:
        d_model:  the input embedding size which is 2560
        label_name: ss(secondary structure), rsa(relative solvent accessibility)
        d_ff: dimension of feed forward layer(hidden layer)
        nhead: how many head about multi head attention mechanism
        num_layers: the number of sub-encoder-layers in the encoder
        dropout: the dropout value
        encoder_activation: apply ReLU to the shared encoder output (default True)
    
    Returns: models

    '''
    if not isinstance(d_model, int):
        d_model = 2560
    if not isinstance(d_ff, int):
        d_ff = 2560
    if not isinstance(nhead, int):
        nhead = 8
    if not isinstance(num_layers, int):
        num_layers = 1
    if not isinstance(dropout, float):
        dropout = 0.1
    if not isinstance(hidden_layer, list):
        hidden_layer = [100, 2]
    model = CustomMLP(select_tasks=select_tasks,d_model=d_model, hidden_layer=hidden_layer, dropout=dropout, encoder_activation=encoder_activation)

    return model


if __name__ == '__main__':
    model = make_model(select_tasks=["ss", "rsa", "disorder"])
    print(model)
