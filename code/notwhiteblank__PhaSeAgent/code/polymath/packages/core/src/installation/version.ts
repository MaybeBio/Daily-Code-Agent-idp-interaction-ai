declare global {
  const POLYMATH_VERSION: string
  const POLYMATH_CHANNEL: string
}

export const InstallationVersion =
  typeof POLYMATH_VERSION === "string"
    ? POLYMATH_VERSION
    : process.env.POLYMATH_BUILD_ID
      ? `local-${process.env.POLYMATH_BUILD_ID}`
      : "local"
export const InstallationChannel = typeof POLYMATH_CHANNEL === "string" ? POLYMATH_CHANNEL : "local"
export const InstallationLocal = InstallationChannel === "local"
