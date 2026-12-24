# LLM status - plan

Issue: #543 (part of the LLM chat panel, see `plans/ui/LLM_CHAT_PLAN.md`)

## Goal

- The Hera server downloads the LLM, not the `ollama-pull` container.
- The UI shows, only when it applies:
  - whether Ollama is running,
  - whether the model is downloaded,
  - the download percent while it downloads.
- It works the same with or without Docker. The server only talks to Ollama.

## Server

1. Ollama address from `OLLAMA_HOST` (default `http://localhost:11434`).
   Model name from `RAG_OLLAMA_MODEL` (default `llama3`), the same setting the RAG uses.
2. On start, check Ollama with a short connect timeout, so a missing Ollama fails fast.
   - No Ollama: do nothing.
   - Model there (`GET /api/tags`): ready.
   - Model missing: start the download (`POST /api/pull`) in the background.
3. Keep the download state in memory: total, completed, error.
   Only one download at a time.
4. New endpoint, `GET /llm/status`, for example:
   `{ "ollama": true, "models": [{ "name": "llama3", "ready": false, "downloading": true, "total": 4.7e9, "completed": 3.2e9, "error": null }] }`
   `models` is a list so more models can be shown later; today it holds the one model the server tracks.
   Each call checks Ollama again, unless the model is ready, downloading, or failed.
   So a server that started before Ollama still finds it.
5. A failed download keeps its error. It is not tried again until the server restarts.

## Docker compose

- Remove the `ollama-pull` service.
- Qdrant, Cassandra and `rag` no longer wait for it.
  The RAG needs llama3 only to answer, not to start or to build its index.

## Client

- A small LLM status in the top bar. Later it moves into the chat panel (Step 1 of the chat plan).
- What it shows:
  - no Ollama: nothing,
  - downloading: `llama3 68.412%`,
  - ready: a small "LLM ready" icon,
  - error: a warning with the message.
- Ask `/llm/status` every 2 s while downloading. Stop asking once it is ready, or when there is no Ollama.

## Tests

- Server: status and download against a fake Ollama (missing, ready, downloading, error).
- Client: the status shows the right thing for each case. Follow `ui/client/TEST_UI.md`.

## Open questions

- Decided: the server starts the download by itself when Ollama is up and the model is missing. No "Download" button.
- If the server restarts mid-download, it starts the pull again. Ollama resumes from where it stopped. Is that enough?
