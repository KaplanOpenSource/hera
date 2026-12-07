import { create } from 'zustand';
import { OllamaTokenCounts } from '../components/chat/ChatTokens';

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

// Each chat's pairs, by chat id; oldest first, and the last one may still be streaming.
export type ChatsById = { [chatId: string]: ChatTurn[] };

interface ChatStore {
  chats: ChatsById;
  addQuestion: (chatId: string, question: string) => void; // Adds a pair with no answer yet; starts the chat if new
  addAnswerText: (chatId: string, text: string) => void; // Adds one word message to the last pair's answer and live count
  setLastTokens: (chatId: string, tokens: Partial<ChatTurnTokens>) => void; // Changes the last pair's token numbers
  dropChat: (chatId: string) => void;
  clearChats: () => void;
}

// The chats with the last pair of one chat changed; the same chats when that chat has no pairs.
const changeLast = (chats: ChatsById, chatId: string, change: (last: ChatTurn) => ChatTurn): ChatsById => {
  const pairs = chats[chatId];
  if (!pairs || pairs.length === 0) {
    return chats;
  }
  const last = pairs[pairs.length - 1];
  return { ...chats, [chatId]: [...pairs.slice(0, -1), change(last)] };
};

// The LLM chats: question and answer pairs with their token numbers, by chat id, for the open project.
export const useChatStore = create<ChatStore>((set, get) => ({
  chats: {},
  addQuestion: (chatId, question) => {
    const pairs = get().chats[chatId] ?? [];
    set({ chats: { ...get().chats, [chatId]: [...pairs, { question, answer: '', tokens: NO_TOKENS }] } });
  },
  addAnswerText: (chatId, text) => {
    set({
      chats: changeLast(get().chats, chatId, (last) => {
        const tokens = { ...last.tokens, liveCount: last.tokens.liveCount + 1 };
        return { ...last, answer: last.answer + text, tokens };
      }),
    });
  },
  setLastTokens: (chatId, tokens) => {
    set({
      chats: changeLast(get().chats, chatId, (last) => {
        return { ...last, tokens: { ...last.tokens, ...tokens } };
      }),
    });
  },
  dropChat: (chatId) => {
    const chats = { ...get().chats };
    delete chats[chatId];
    set({ chats });
  },
  clearChats: () => {
    set({ chats: {} });
  },
}));
