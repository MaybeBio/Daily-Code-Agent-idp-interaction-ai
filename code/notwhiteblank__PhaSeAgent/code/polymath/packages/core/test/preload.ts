import path from "path"

process.env.POLYMATH_DB = ":memory:"
process.env.POLYMATH_MODELS_PATH = path.join(import.meta.dir, "plugin", "fixtures", "models-dev.json")
process.env.POLYMATH_DISABLE_MODELS_FETCH = "true"
