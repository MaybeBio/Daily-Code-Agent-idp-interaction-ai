# OpenDNA Community Model Licence 1.0

**This licence covers trained model weights, not the OpenDNA software.** The
software is [AGPL-3.0-only](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/LICENSE). The weights it loads are licensed here,
and the two are deliberately separate because they are different kinds of
thing with different histories.

**It does not cover every head.** The `solubility` head is **CC BY-SA 2.1 JP**
and is not licensed under this document; see
[models/solubility.README.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/models/solubility.README.md). Each model card
states which licence its weights carry. Where a card and this file disagree,
the card is right.

> **Not a lawyer's work.** This was drafted by the project, not by counsel. If
> you are deciding whether your use is permitted, read it with your own legal
> advice rather than relying on the project's summary of it.

## 1. What you may do without asking

Permission is granted, free of charge, to any person or organisation to use,
copy, study, modify and redistribute the covered weights for:

- **Research**, published or unpublished, commercial or academic.
- **Evaluation**, including inside a company deciding whether to buy anything.
- **Internal use** — running predictions on your own sequences, by people at
  your own organisation, however many of them there are and whatever they are
  working on, including work you intend to commercialise later.
- **Teaching**, and any use by a non-profit or public body.

Internal use is deliberately wide. A pharmaceutical company that installs
OpenDNA and predicts disorder on its own unpublished sequences needs nothing
from anybody, and that is the use this project was built for.

## 2. What requires an agreement

A separate commercial licence is required to:

- **Distribute the weights, or anything derived from them, to a third party**
  as part of a product or service you supply, whether or not you charge for it
  separately.
- **Offer prediction from these weights over a network** to anyone outside
  your own organisation — a hosted service, an API, a web tool.
- **Redistribute the weights as part of a model collection or platform** that
  you operate commercially.

Enquiries, including from anyone unsure which section they are in:
**licensing@dyber.org**. See [COMMERCIAL.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/COMMERCIAL.md). The answer may
well be "section 1 covers you", and that answer is free.

## 3. Conditions on any use

- **Attribution.** Cite the training dataset named in the model card. Those
  citations are the dataset licences' own requirement and are not the
  project's to waive. `opendna` prints what a methods section needs; the
  Python package returns it from `Run.cite()`.
- **Keep the card with the weights.** A weights file travelling without its
  model card is a number travelling without its limitations, which is the
  thing this project exists to prevent. Redistribution under section 1 must
  carry the card and this licence.
- **Do not misreport what the weights do.** The measured figures and the
  stated limitations are in the card. Presenting a prediction from these
  weights as more than the card says it is — as a clinical result, a safety
  claim, or an accuracy the card does not support — is outside this
  permission.

## 4. What this is not

- **Not an open-source licence.** It restricts a field of use, so it does not
  meet the Open Source Definition and should not be described as open source.
  Calling it that would be the kind of overclaim this project is a reaction
  to.
- **Not a warranty.** The weights are provided as-is. The model cards state
  what was measured, on what, and where the figures do not generalise; nothing
  here adds a guarantee on top of them.
- **Not a barrier, and worth saying plainly.** Three of these heads are under
  1 MB and train in minutes on data anybody can download — DisProt, CATH and
  wwPDB, and Tsuboyama et al., all CC BY 4.0 or CC0 — using the recipe in
  [training/README.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/training/README.md) with a fixed seed. The data placed
  no condition on how these weights are licensed; this restriction is a
  commercial decision, not an inheritance. Anyone determined to have these
  numbers can retrain them without this file. What it does is ask the people
  who would rather not to talk to us first.

## 5. If you breach it

Rights under section 1 end if you do something section 2 reserves, and resume
if you stop within 30 days of being told. Nothing here affects anybody who
received the weights from you in good faith under section 1.

## 6. Whether this is even enforceable as copyright

Whether trained weights attract copyright at all is unsettled, and differs
between jurisdictions. This project is not going to assert otherwise in its
own favour — it already declines to do so about whether weights are a
derivative work of their training data, and the reasoning is the same. Where
copyright does not reach, what is left is the agreement you accepted to obtain
the files. That is why the weights are distributed from a repository that
records acceptance rather than as an anonymous download.

---

Copyright © Zachary Kleckner. The covered weights are those distributed from
the `dyber-pqc/opendna-*` model repositories whose cards name this licence.
