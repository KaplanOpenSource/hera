import { create } from 'zustand';
import { LlmChatPair } from '../api/ServerApi';
import { NO_PROJECT } from './useProjectStore';

interface ChatStore {
  projectName: string; // The project this chat belongs to
  pairs: LlmChatPair[]; // Oldest first; the last one may still be streaming
  startChat: (projectName: string) => void; // Empties the chat, for this project
  addQuestion: (question: string) => void; // Adds a pair with no answer yet
  addAnswerText: (text: string) => void; // Adds text to the last pair's answer
}

// The LLM chat: plain question and answer pairs, for one project at a time.
export const useChatStore = create<ChatStore>((set, get) => ({
  projectName: NO_PROJECT,
  pairs: [],
  startChat: (projectName) => {
    set({ projectName, pairs: [] });
  },
  addQuestion: (question) => {
    set({ pairs: [...get().pairs, { question, answer: '' }] });
  },
  addAnswerText: (text) => {
    const pairs = get().pairs;
    if (pairs.length === 0) {
      return;
    }
    const last = pairs[pairs.length - 1];
    set({ pairs: [...pairs.slice(0, -1), { ...last, answer: last.answer + text }] });
  },
}));
