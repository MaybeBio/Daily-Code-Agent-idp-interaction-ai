# Commercial licensing

OpenDNA is published under the [GNU Affero General Public License v3.0](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/LICENSE).
That is the only licence under which you receive it here, and for most people
it is the right one: use it, read it, change it, run it on your own sequences,
publish what you find. Nothing below takes anything away from that.

This file exists because AGPL-3.0 asks something of you that a company may not
be able to give, and because there is a second way to get the same software
without it.

## What AGPL-3.0 requires

Three obligations matter in practice. None of them is triggered by *using*
OpenDNA.

- **If you distribute it, you distribute the source**, including the source of
  your changes, under the same licence. Handing a modified `opendna` binary to
  another company, shipping it inside a product, or putting it on a customer's
  workstation all count.
- **If you let people use it over a network, the same applies.** This is the
  clause that distinguishes the Affero licence from the ordinary GPL. Wrapping
  OpenDNA in an internal web service and giving other teams access to it means
  those users are entitled to the corresponding source. A hosted product built
  on it means your customers are.
- **Combining it with your own code makes the combination AGPL-3.0.** Linking a
  proprietary module against these crates, or building a closed pipeline that
  incorporates them, carries the licence into the result.

Running OpenDNA internally on your own data, by people at your own keyboards,
distributes nothing and triggers none of this. A pharmaceutical company that
installs the CLI on a workstation and predicts disorder on its own sequences
has no obligation at all. **If that is what you are doing, you do not need to
read any further and you do not need to buy anything.**

## The commercial licence

For anyone the above does not suit, the same software is available under a
separate commercial licence that removes those three conditions. Because the
copyright in every line of this repository is held by one party, that party can
grant terms other than the Affero licence, and does.

A commercial licence is what you want if you intend to:

- embed OpenDNA in a product you ship to customers without publishing its
  source;
- offer it, or something built on it, as a hosted or network-accessible
  service;
- link it against proprietary code and keep that code proprietary;
- or satisfy a procurement or legal review that will not approve copyleft in a
  shipped dependency, which is the most common reason in practice.

It is a paid licence, priced per engagement rather than from a list, because
what it is worth depends on what it is attached to. Enquiries, including from
anyone unsure which side of the line they are on: **licensing@dyber.org**.

Asking costs nothing, and the answer may well be "you are fine under the
AGPL" — that answer is free and we would rather give it than have you buy a
licence you did not need.

## What a commercial licence does not change

Four things are the same under either licence, and no payment alters them.

- **The model weights are licensed separately**, under
  [LICENSE-MODELS.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/LICENSE-MODELS.md) rather than this document. A
  commercial licence for the software does not carry the weights with it, and
  the two are quoted together or not at all — ask, and you get one answer
  covering both.
- **One head cannot be licensed commercially at any price.** The solubility
  head is CC BY-SA 2.1 JP, inherited from eSOL, and that share-alike condition
  travels with it no matter what anybody pays. It is the single most important
  thing to take to counsel before embedding OpenDNA in something you sell, and
  the honest options are to exclude that head from what you ship or to retrain
  it on data you can license. [models/README.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/models/README.md) and the
  card give the reasoning.
- **The dataset licences are the datasets'.** See
  [datasets/README.md](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/datasets/README.md). Attribution requirements are real
  obligations, not courtesies.
- **Third-party dependencies keep their own terms**, including the MPL-2.0 code
  that reaches the shipped binary. `deny.toml` is the policy and
  `cargo deny check licenses` is the gate.
- **The measurements do not improve.** Every accuracy figure, every stated
  limitation and every "this has no external benchmark" in the model cards
  applies identically. A commercial licence buys different copyright terms. It
  does not buy a warranty, a different number, or a claim this project is not
  prepared to defend.

## Support

A licence is not a support contract and this file does not offer one. If you
need a response-time commitment, a maintenance window, or someone to call,
that is a separate agreement — ask at the same address.

## History

Releases up to and including `v0.6.0-rc1` were published under Apache-2.0.
That grant is irrevocable for the code as it stood: anyone may take the tree at
its last Apache-2.0 commit and continue under those terms indefinitely. The
text is kept at [LICENSE-APACHE](https://github.com/dyber-pqc/OpenDNA/blob/HEAD/LICENSE-APACHE) so the record is in the
repository rather than only in its history. The Affero licence governs from
`v0.7.0` onward.
