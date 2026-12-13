"""Harbor entry point for a task image provisioned with PhaSeAgent."""

from pathlib import Path
from shlex import join
from tempfile import TemporaryDirectory
from uuid import uuid4

from harbor.agents.base import BaseAgent
from harbor.environments.base import BaseEnvironment
from harbor.models.agent.context import AgentContext


class PhaSeAgentHarbor(BaseAgent):
    @staticmethod
    def name() -> str:
        return "phaseagent"

    def version(self) -> str | None:
        return None

    async def setup(self, environment: BaseEnvironment) -> None:
        result = await environment.exec("command -v phaseagent && test -d /app", env=self.extra_env)
        if result.return_code:
            raise RuntimeError(f"The task image needs PhaSeAgent on PATH and /app: {result.stderr}")

    async def run(self, instruction: str, environment: BaseEnvironment, context: AgentContext) -> None:
        if not self.model_name:
            raise ValueError("Harbor must specify the PhaSeAgent model as provider/model")
        prompt_path = f"/tmp/phaseagent-instruction-{uuid4().hex}.md"
        with TemporaryDirectory(prefix="phaseagent-harbor-") as temp:
            instruction_file = Path(temp) / "instruction.md"
            instruction_file.write_text(instruction, encoding="utf-8")
            await environment.upload_file(instruction_file, prompt_path)
        env = dict(self.extra_env)
        timeout = int(env.pop("PHASEAGENT_HARBOR_TIMEOUT_SECONDS", "86400"))
        if timeout <= 0:
            raise ValueError("PHASEAGENT_HARBOR_TIMEOUT_SECONDS must be positive")
        args = [
            "phaseagent", "run", "--biomnibench", prompt_path,
            "--model", self.model_name, "--timeout", str(timeout),
        ]
        result = await environment.exec(join(args), cwd="/app", env=env)
        (self.logs_dir / "phaseagent.log").write_text(
            "\n".join(filter(None, (result.stdout, result.stderr))), encoding="utf-8",
        )
        if result.return_code:
            raise RuntimeError(f"PhaSeAgent returned exit code {result.return_code}; see phaseagent.log")
