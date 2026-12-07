import { create } from 'zustand';
import { ChatObj } from '../objects/ChatObj';
import { ChatTurn } from '../objects/ChatTurn';

// Each chat's turns, by chat id; oldest first, and the last one may still be streaming.
export type ChatsById = { [chatId: string]: ChatTurn[] };

const NO_TURNS: ChatTurn[] = [];

interface ChatStore {
  chats: ChatsById;
  updateChat: (chatId: string, change: (chat: ChatObj) => ChatTurn[]) => void; // Starts the chat if new; a dropped chat stays dropped when nothing changed
  dropChat: (chatId: string) => void;
  clearChats: () => void;
}

// The LLM chats: question and answer turns with their token numbers, by chat id, for the open project.
export const useChatStore = create<ChatStore>((set, get) => ({
  chats: {},
  updateChat: (chatId, change) => {
    // Reads the latest chats, so fast stream messages never work on an old copy.
    set((state) => {
      const turns = state.chats[chatId] ?? NO_TURNS;
      const changed = change(new ChatObj(turns));
      if (changed === turns) {
        return state;
      }
      return { chats: { ...state.chats, [chatId]: changed } };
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
