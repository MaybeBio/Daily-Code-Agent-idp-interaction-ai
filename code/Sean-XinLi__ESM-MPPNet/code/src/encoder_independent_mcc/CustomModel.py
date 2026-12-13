import torch
from torch.nn import Module, Linear, TransformerEncoderLayer, TransformerEncoder, ReLU, LayerNorm, MSELoss, CrossEntropyLoss, BCEWithLogitsLoss
from torch.nn.functional import softmax
import torchvision.ops as ops


class Generator(Module):
    def __init__(self, d_model, hidden_layer, output_size):
        # d_model is the input embedding weight which is 2560
        # vocab_size is 8 classes of ss
        # label_name : 'ss' : models for secondary structure; 'rsa' : models for relative solvent accessibility; 'disorder': models for intrinsic disorder
        super(Generator, self).__init__()
        self.vocab_size = output_size
        # initialize the linear layer
        self.fc1 = Linear(d_model, hidden_layer)
        self.layer_norm1 = LayerNorm(hidden_layer)
        self.relu = ReLU()
        self.project = Linear(hidden_layer, self.vocab_size)

    def forward(self, x):
        # just let the input go through a simple 3-layers MLP
        # no need to softmax, because cross entropy will do that
        # shape of the MLP is (batch_size,max_len,vocab_size)
        # need to switch the second and third dimension
        # because the second argument of the cross entropy is vocab_size or classes number

        out = self.fc1(x)
        out = self.layer_norm1(out)
        out = self.relu(out)
        out = self.project(out)
        return out


class TransformerLayer(Module):
    def __init__(self, d_model, label_name, regression, nhead, d_ff, num_layers, dropout):
        super(TransformerLayer, self).__init__()
        self.encoder_layer = TransformerEncoderLayer(d_model, nhead, d_ff, dropout, batch_first=True)

        self.encoder = TransformerEncoder(self.encoder_layer, num_layers)
        if regression == "mse":
            self.output_size = 1
        elif regression == "cer":
            self.output_size = 2

        if label_name == "ss":
            self.generator = Generator(d_model, d_ff, output_size=8)
        elif label_name == "rsa":
            self.generator = Generator(d_model, d_ff, output_size=self.output_size)
        elif label_name == "disorder" or label_name == 'domain' or label_name == 'bind':
            self.generator = Generator(d_model, d_ff, output_size=2)

    def encode(self, x):
        return self.encoder(x)

    def forward(self, source):
        # source is input
        return self.generator(self.encode(source))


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
            log_p = log_p[log_p != 0]
            target = target[target != self.ignore_index]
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

class BCEWithLogitsLoss_with_ignore(BCEWithLogitsLoss):
    def __init__(self, pos_weight=None, ignore_index=None):
        super(BCEWithLogitsLoss_with_ignore, self).__init__(pos_weight=pos_weight)
        self.ignore_index = ignore_index

    def forward(self,input,target):
        if self.ignore_index is None:
            return super(BCEWithLogitsLoss_with_ignore, self).forward(input, target)
        else:
            mask = (target!=self.ignore_index)
            input = input[mask]
            target = target[mask]
            assert input.shape == target.shape
            
            return super(BCEWithLogitsLoss_with_ignore,self).forward(input,target)

class MSELoss_with_ignore(MSELoss):
    def __init__(self, ignore_index=None):
        super(MSELoss_with_ignore, self).__init__()
        self.ignore_index = ignore_index

    def forward(self, input, target):
        if self.ignore_index is None:
            return super(MSELoss_with_ignore, self).forward(input, target)
        else:
            if input.shape != target.shape:
                raise TypeError(f'input.shape:{input.shape}===target.shape:{target.shape}')
            # False mean the value need be mask
            mask = (target != self.ignore_index)
            input = input[mask]
            target = target[mask]
            assert input.shape == target.shape
            return super(MSELoss_with_ignore, self).forward(input, target)


def make_model(d_model=2560, label_name='ss', regression="mse", d_ff=None, nhead=None, num_layers=None, dropout=None):
    '''

    Args:
        d_model:  the input embedding size which is 2560
        label_name: ss(secondary structure), rsa(relative solvent accessibility)
        regression: the loss calculation method for regression task,
                    "mse" is for MSELoss; "cer" is for CrossEntropyLoss

        d_ff: dimension of feed forward layer(hidden layer)
        nhead: how many head about multi head attention mechanism
        num_layers: the number of sub-encoder-layers in the encoder
        dropout: the dropout value

    Returns: models

    '''
    if not isinstance(d_ff, int):
        d_ff = 2560
    if not isinstance(nhead, int):
        nhead = 8
    if not isinstance(num_layers, int):
        num_layers = 1
    if not isinstance(dropout, float):
        dropout = 0.1
    model = TransformerLayer(d_model, label_name,regression, nhead, d_ff, num_layers, dropout)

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


class CustomMLP(Module):
    def __init__(self, in_channels, hidden_channels, dropout=0.0):
        super(CustomMLP, self).__init__()
        self.gen = ops.MLP(in_channels=in_channels, hidden_channels=hidden_channels, inplace=False, dropout=dropout)
        self.output_dim = hidden_channels[-1]

    def forward(self, x):
        if x.ndim != 2:
            raise ValueError(f"residue MLP expects [batch, embedding_dim], got {tuple(x.shape)}")
        return self.gen(x)


def make_model3(d_model=2560, hidden_channels=None, d_ff=None, nhead=None, num_layers=None, dropout=None):
    '''

    Args:
        d_model:  the input embedding size which is 2560
        label_name: ss(secondary structure), rsa(relative solvent accessibility)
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
    if not isinstance(hidden_channels, list):
        hidden_channels = [100, 3]
    # d_model = 1152
    model = CustomMLP(in_channels=d_model, hidden_channels=hidden_channels, dropout=dropout)

    return model

if __name__ == '__main__':
    model = make_model()
    print(model)
