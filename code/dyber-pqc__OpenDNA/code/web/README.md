# opendna.app

The project's website: static files served by a Cloudflare Worker, on
`opendna.app` and nowhere else.

```
public/
  index.html    the whole page, styles inline -- one request, no build step
  404.html      a real 404, not a rewrite to the home page
  mark.svg      the logo; adapts to light and dark through its own media query
wrangler.toml   the Worker: assets only, no server-side code
```

There is no bundler, no framework and no `src/`. A page this size does not
need a build, and a build is one more thing that can be broken on the day you
want to change a sentence.

## Run it locally

```bash
npm install
npx wrangler dev
```

`wrangler` is pinned to 4.176.0 in `package.json`. The version matters: 4.67
ships a Workers runtime that caps `compatibility_date` at 2026-02-19 and
crashes on startup for an assets-only Worker, which costs an afternoon to
diagnose if you let `npx` pick whatever it likes.

## Deploy

Deploying needs a Cloudflare account that holds the `opendna.app` zone, and
wrangler authenticates in a browser:

```bash
npx wrangler login
npx wrangler deploy
```

Check first without publishing anything:

```bash
npx wrangler deploy --dry-run
```

## What the configuration says, and why

- **No `main`.** There is no server-side code. An assets-only Worker is
  allowed to omit the entrypoint, and inventing one would mean maintaining a
  file whose only job is to exist.
- **`workers_dev = false`.** Without it the same site is also published at
  `<name>.workers.dev`, which is a second public address for content that has
  exactly one.
- **`not_found_handling = "404-page"`.** The single-page-application setting
  answers `200 OK` with the home page for any unknown path, which tells a
  reader a page exists when it does not. This is a site of documents.
- **One route, the apex.** Cloudflare Custom Domains match the hostname
  exactly, so a Worker on `opendna.app` never sees `www.opendna.app`. If www
  should work, either add a second `[[routes]]` entry for it or point it at the
  apex with a redirect rule — the redirect is cheaper and keeps one canonical
  address.

A Custom Domain cannot be created over an existing CNAME for the same
hostname. If the first deploy refuses the route, that is usually why.

## Keeping it honest

The page states measured numbers, and every one of them comes from a model
card in this repository rather than from a marketing pass. It also carries the
two things a visitor would otherwise discover by wasting an afternoon: the
weights are not published yet, so a fresh install predicts nothing, and the
installers are unsigned. When either changes, the notice in `index.html` under
"Read this before you download" has to change with it — and the roadmap is the
list of what is still true.
