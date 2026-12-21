import type { Feature, FeatureCollection } from 'geojson';
import { deserialize } from 'flatgeobuf/geojson';
import type { HeaderMeta } from 'flatgeobuf';
import { ProjectEntire, ProjectName } from '@shared/types';
import type { ChatTurn } from '../objects/ChatTurn';
import { ApiCall } from './ApiCall';

// What GET /init answers. Any piece may be missing: the server collects each
// one on its own and names the failures in `problems` (see init_data.py).
export type InitData = {
  ready: boolean,
  projects?: ProjectName[],
  datatypes?: { [key: string]: string },
  toolkitDocs?: any[],
  project?: ProjectEntire,
  server?: { heraVersion?: string, username?: string, inDocker?: boolean },
  problems?: { [piece: string]: string },
};

export type CorsInfo = {
  origins?: string[],
};

// One Ollama model and its download, inside the GET /llm/status answer.
export type LlmModelStatus = {
  name: string,
  ready: boolean,
  downloading: boolean,
  total: number,
  completed: number,
  error: string | null,
};

// The RAG inside the GET /llm/status answer: is it up, and its Ollama model (see rag_health.py).
export type RagStatus = {
  up: boolean,
  model: string | null,
};

// What GET /llm/status answers: is Ollama there, each model's state, and the RAG (null without one).
export type LlmStatusAnswer = {
  ollama: boolean,
  models: LlmModelStatus[],
  rag: RagStatus | null,
};

// One doc piece the RAG found, inside the POST /llm/chat pieces message (see hera/utils/rag/serve.py).
export type RagChunk = {
  source: string,
  section: string | null,
  chunk_type: string | null,
  metadata: { [key: string]: any },
  score: number,
  excerpt: string,
};

// The kind of one message on the POST /llm/chat stream (see ui/server/rag_chat.py).
export enum LlmChatKind {
  Pieces = 'pieces',
  PromptEstimate = 'prompt_estimate',
  Token = 'token',
  Usage = 'usage',
  Done = 'done',
  Error = 'error',
}

// One message on the POST /llm/chat stream: pieces, prompt estimate, words, usage, then done; or an error.
export type LlmChatMessage = {
  kind: LlmChatKind,
  chunks?: RagChunk[],
  text?: string,
  error?: string,
  // Prompt estimate: the RAG's guess. Usage: null when Ollama skipped it for a cached prompt.
  prompt_tokens?: number | null,
  // Prompt estimate only: the RAG's guess for the doc pieces part.
  pieces_tokens?: number | null,
  // Prompt estimate only: the RAG's guess for the project part; null without a project.
  project_tokens?: number | null,
  // Prompt estimate only: the RAG's guess for the earlier chat part; null when no pair was sent.
  history_tokens?: number | null,
  // Prompt estimate only: how many earlier pairs the RAG put in the prompt; it drops the oldest to fit.
  history_pairs?: number,
  answer_tokens?: number,
};

// One earlier question in the chat and its answer text.
export type LlmChatPair = {
  question: string,
  answer: string,
};

// One saved chat in the GET /llm/chats/{project} answer; the title is its first question.
export type SavedChatItem = {
  chatId: string,
  title: string,
  turnCount: number,
};

// What GET /llm/chats/{project} answers: the saved chats, newest first, and whether the project can save.
export type SavedChatList = {
  canSave: boolean,
  chats: SavedChatItem[],
};

// One saved chat file: its turns, as ChatObj keeps them.
export type SavedChatFile = {
  turns: ChatTurn[],
};

export type JupyterEnsureAnswer = {
  port: number,
};

// A map bbox in WGS84 degrees: west, south, east, north.
export type GeoBbox = [number, number, number, number];

// What GET /geoshapes answers, decoded. dotsLimit is set when the server sent
// one dot per shape: the most full shapes it sends for one bbox.
export type GeoShapesAnswer = {
  shapes: FeatureCollection,
  dotsLimit: number | null,
};

// The FlatGeobuf title the server writes on dots, see geo_shapes.dots_title.
const DOTS_TITLE = /^dots max=(\d+)$/;

// Every call to /init, /cors, /llm/status, /llm/chat, /llm/chats, /jupyter/ensure, /geoshapes and /hgt. Each method
// answers data, or null when the call failed; llmChat streams and answers false.
export class ServerApi extends ApiCall {
  // Everything the UI needs to start. Not ready yet carries no data.
  async init(wantedProjectName?: string): Promise<InitData | null> {
    const params: { [key: string]: string } = {};
    if (wantedProjectName) {
      params.project = wantedProjectName;
    }
    return await this.getJson('/init', params, { label: 'init' });
  }

  // A shapes file (.shp, .geojson, .fgb) from the server's disk, in WGS84.
  // With a bbox, only the full shapes in it, and no toasts: it runs on every map move.
  async geoShapes(path: string, bbox?: GeoBbox): Promise<GeoShapesAnswer | null> {
    const params: { [key: string]: string } = { path };
    let silent = false;
    if (bbox) {
      params.bbox = bbox.join(',');
      silent = true;
    }
    const bytes = await this.getBytes('/geoshapes', params, { label: 'geoshapes', silent });
    if (!bytes) {
      return null;
    }
    const features: Feature[] = [];
    // No bytes means no shapes: GDAL cannot write an empty FlatGeobuf.
    if (bytes.byteLength === 0) {
      return { shapes: { type: 'FeatureCollection', features }, dotsLimit: null };
    }
    let dotsLimit: number | null = null;
    const readTitle = (header: HeaderMeta) => {
      const match = header.title?.match(DOTS_TITLE);
      if (match) {
        dotsLimit = Number(match[1]);
      }
    };
    for await (const feature of deserialize(new Uint8Array(bytes), { headerMetaFn: readTitle })) {
      features.push(feature as Feature);
    }
    return { shapes: { type: 'FeatureCollection', features }, dotsLimit };
  }

  // An SRTM .hgt file from the server's disk, as GeoTIFF bytes.
  async hgt(path: string): Promise<ArrayBuffer | null> {
    return await this.getBytes('/hgt', { path }, { label: 'hgt' });
  }

  // The origins the server's CORS setup allows, for the header indicator.
  async cors(): Promise<CorsInfo | null> {
    return await this.getJson('/cors', {}, { label: 'cors', silent: true });
  }

  // Is Ollama there, is the LLM downloaded, how far the download got. Quiet: it is polled.
  async llmStatus(): Promise<LlmStatusAnswer | null> {
    return await this.getJson('/llm/status', {}, { label: 'llm status', silent: true });
  }

  // Streams the doc pieces for a question, then the LLM answer word by word. False when the call failed.
  async llmChat(
    question: string,
    llm: boolean,
    onMessage: (message: LlmChatMessage) => void,
    signal: AbortSignal,
    projectName?: string,
    history?: LlmChatPair[],
  ): Promise<boolean> {
    const body: { question: string, llm: boolean, projectName?: string, history?: LlmChatPair[] } = { question, llm };
    // No name leaves the project out of the prompt.
    if (projectName) {
      body.projectName = projectName;
    }
    if (history && history.length > 0) {
      body.history = history;
    }
    return await this.postJsonLines('/llm/chat', body, onMessage, signal, { label: 'llm chat' });
  }

  // The saved chats of a project, and whether it can save.
  async llmChats(projectName: string): Promise<SavedChatList | null> {
    return await this.getJson(this.chatsPath(projectName), {}, { label: 'llm chats' });
  }

  // One saved chat, by its id.
  async llmChatLoad(projectName: string, chatId: string): Promise<SavedChatFile | null> {
    return await this.getJson(this.chatPath(projectName, chatId), {}, { label: 'load chat' });
  }

  // Writes the whole chat, new or not.
  async llmChatSave(projectName: string, chatId: string, turns: ChatTurn[]): Promise<any | null> {
    return await this.putJson(this.chatPath(projectName, chatId), { turns }, { label: 'save chat' });
  }

  async llmChatDelete(projectName: string, chatId: string): Promise<any | null> {
    return await this.deleteJson(this.chatPath(projectName, chatId), { label: 'delete chat' });
  }

  private chatsPath(projectName: string): string {
    return `/llm/chats/${encodeURIComponent(projectName)}`;
  }

  private chatPath(projectName: string, chatId: string): string {
    return `${this.chatsPath(projectName)}/${encodeURIComponent(chatId)}`;
  }

  // Starts (or reuses) a Jupyter server for the given root directory.
  async ensureJupyter(rootDir: string, dark: boolean): Promise<JupyterEnsureAnswer | null> {
    return await this.postJson('/jupyter/ensure', { root_dir: rootDir, dark }, { label: 'jupyter ensure' });
  }
}
