import { create } from 'zustand';
import { OllamaTokenCounts } from '../components/chat/ChatTokens';
import { NO_PROJECT } from './useProjectStore';

// One pair's token numbers; the estimates are null until the RAG sent them.
export type ChatTurnTokens = {
  promptEstimate: number | null,
  piecesEstimate: number | null,
  projectEstimate: number | null,
  historyEstimate: number | null,
  liveCount: number, // About one token per word message, so close, not exact
  ollamaCounts: OllamaTokenCounts | null, // Null until Ollama's usage message came
};

// One question and answer in the chat, with its token numbers; only question and answer go to the server.
export type ChatTurn = {
  question: string,
  answer: string,
  tokens: ChatTurnTokens,
};

const NO_TOKENS: ChatTurnTokens = {
  promptEstimate: null,
  piecesEstimate: null,
  projectEstimate: null,
  historyEstimate: null,
  liveCount: 0,
  ollamaCounts: null,
};

interface ChatStore {
  projectName: string; // The project this chat belongs to
  pairs: ChatTurn[]; // Oldest first; the last one may still be streaming
  startChat: (projectName: string) => void; // Empties the chat, for this project
  addQuestion: (question: string) => void; // Adds a pair with no answer yet
  addAnswerText: (text: string) => void; // Adds one word message to the last pair's answer and live count
  setLastTokens: (tokens: Partial<ChatTurnTokens>) => void; // Changes the last pair's token numbers
}

// The LLM chat: question and answer pairs with their token numbers, for one project at a time.
export const useChatStore = create<ChatStore>((set, get) => ({
  projectName: NO_PROJECT,
  pairs: [],
  startChat: (projectName) => {
    set({ projectName, pairs: [] });
  },
  addQuestion: (question) => {
    set({ pairs: [...get().pairs, { question, answer: '', tokens: NO_TOKENS }] });
  },
  addAnswerText: (text) => {
    const pairs = get().pairs;
    if (pairs.length === 0) {
      return;
    }
    const last = pairs[pairs.length - 1];
    const tokens = { ...last.tokens, liveCount: last.tokens.liveCount + 1 };
    set({ pairs: [...pairs.slice(0, -1), { ...last, answer: last.answer + text, tokens }] });
  },
  setLastTokens: (tokens) => {
    const pairs = get().pairs;
    if (pairs.length === 0) {
      return;
    }
    const last = pairs[pairs.length - 1];
    set({ pairs: [...pairs.slice(0, -1), { ...last, tokens: { ...last.tokens, ...tokens } }] });
  },
}));
