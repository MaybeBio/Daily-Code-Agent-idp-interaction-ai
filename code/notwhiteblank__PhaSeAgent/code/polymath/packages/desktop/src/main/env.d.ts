interface ImportMetaEnv {
  readonly POLYMATH_CHANNEL: string
}

interface ImportMeta {
  readonly env: ImportMetaEnv
}

declare module "virtual:polymath-server" {
  export namespace Server {
    export const listen: typeof import("../../../polymath/dist/types/src/node").Server.listen
    export type Listener = import("../../../polymath/dist/types/src/node").Server.Listener
  }
  export namespace Config {
    export const get: typeof import("../../../polymath/dist/types/src/node").Config.get
    export type Info = import("../../../polymath/dist/types/src/node").Config.Info
  }
  export const bootstrap: typeof import("../../../polymath/dist/types/src/node").bootstrap
}
