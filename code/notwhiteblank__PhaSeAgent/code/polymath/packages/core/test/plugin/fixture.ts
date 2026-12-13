import { AgentV2 } from "@polymath-ai/core/agent"
import { AISDK } from "@polymath-ai/core/aisdk"
import { Catalog } from "@polymath-ai/core/catalog"
import { CommandV2 } from "@polymath-ai/core/command"
import { Credential } from "@polymath-ai/core/credential"
import { AppNodeBuilder } from "@polymath-ai/core/effect/app-node-builder"
import { LayerNodePlatform } from "@polymath-ai/core/effect/app-node-platform"
import { LayerNode } from "@polymath-ai/core/effect/layer-node"
import { EventV2 } from "@polymath-ai/core/event"
import { FileSystem } from "@polymath-ai/core/filesystem"
import { FSUtil } from "@polymath-ai/core/fs-util"
import { Integration } from "@polymath-ai/core/integration"
import { Location } from "@polymath-ai/core/location"
import { Npm } from "@polymath-ai/core/npm"
import { PluginV2 } from "@polymath-ai/core/plugin"
import { Reference } from "@polymath-ai/core/reference"
import { SkillV2 } from "@polymath-ai/core/skill"
import { Effect, Layer } from "effect"
import { tempLocationLayer } from "../fixture/location"

const npmLayer = Layer.succeed(
  Npm.Service,
  Npm.Service.of({
    add: () => Effect.succeed({ directory: "", entrypoint: undefined }),
    install: () => Effect.void,
    which: () => Effect.succeed(undefined),
  }),
)

export const PluginTestLayer = AppNodeBuilder.build(
  LayerNode.group([
    FileSystem.node,
    FSUtil.node,
    Location.node,
    Npm.node,
    Credential.node,
    EventV2.node,
    LayerNodePlatform.httpClient,
    PluginV2.node,
    AgentV2.node,
    AISDK.node,
    Catalog.node,
    CommandV2.node,
    Integration.node,
    Reference.node,
    SkillV2.node,
  ]),
  [
    [Location.node, tempLocationLayer],
    [Npm.node, npmLayer],
  ],
)
