This directory is deliberately empty of weights.

`caid/Dockerfile` takes a `HEADS` build argument naming the directory the
trained head is copied from. It defaults to `models/`, which is where the
weights live on a machine that has downloaded them — and which is not in git,
because the weights are published separately.

CI has no weights, so it builds the image with `--build-arg HEADS=caid/no-heads`
and gets an image that is complete apart from them. That image cannot predict,
and is not meant to: it is there so that the build itself, the entrypoint, and
every refusal the entrypoint makes are checked on every commit rather than only
on the machine that happens to hold the weights.

Do not put weights here.
