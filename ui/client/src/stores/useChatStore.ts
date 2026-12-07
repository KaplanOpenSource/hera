import { create } from 'zustand';
import { SavedChatItem } from '../api/ServerApi';
import { ChatObj } from '../objects/ChatObj';
import { ChatTurn } from '../objects/ChatTurn';

// One chat in the list; it has turns only while its tab is open.
export type ChatItem = {
  title: string, // The first question; empty before it
  questionCount: number,
  turns: ChatTurn[] | null, // Oldest first, the last may still be streaming; null while the tab is closed
  saved: boolean, // A file of it is on the server
};

export type ChatItemsById = { [chatId: string]: ChatItem };

const NO_TURNS: ChatTurn[] = [];

// The title and question count that go with these turns.
const withTurns = (item: ChatItem, turns: ChatTurn[]): ChatItem => {
  let title = item.title;
  if (turns.length > 0) {
    title = turns[0].question;
  }
  return { ...item, title, questionCount: turns.length, turns };
};

interface ChatStore {
  projectName: string; // The project these chats belong to
  canSave: boolean | null; // Null until the server said
  chats: ChatItemsById;
  lastChatTabId: string | undefined; // The chat tab the user used last; it may have been closed since
  setLastChatTabId: (chatId: string) => void;
  addChat: (chatId: string) => void; // A new chat, not saved yet, with no turns
  updateChat: (chatId: string, change: (chat: ChatObj) => ChatTurn[]) => void; // Skipped for a chat not in the list or without turns
  setTurns: (projectName: string, chatId: string, turns: ChatTurn[]) => void; // Loaded turns; skipped when the project changed or they are there
  dropTurns: (chatId: string) => void; // Its tab closed; a chat never saved leaves the list
  removeChat: (chatId: string) => void;
  markSaved: (projectName: string, chatId: string, turns: ChatTurn[]) => void; // Adds it back when its tab closed before the save ended
  clearChats: (projectName: string) => void;
  setChatList: (projectName: string, canSave: boolean, items: SavedChatItem[]) => void; // Skipped when the project changed since
}

// The LLM chats of the open project, by chat id.
export const useChatStore = create<ChatStore>((set, get) => ({
  projectName: '',
  canSave: null,
  chats: {},
  lastChatTabId: undefined,
  setLastChatTabId: (chatId) => {
    set({ lastChatTabId: chatId });
  },
  addChat: (chatId) => {
    if (get().chats[chatId]) {
      return;
    }
    const item: ChatItem = { title: '', questionCount: 0, turns: [], saved: false };
    set({ chats: { ...get().chats, [chatId]: item } });
  },
  updateChat: (chatId, change) => {
    // Reads the latest chats, so fast stream messages never work on an old copy.
    set((state) => {
      const item = state.chats[chatId];
      if (!item || !item.turns) {
        return state;
      }
      const changed = change(new ChatObj(item.turns));
      if (changed === item.turns) {
        return state;
      }
      return { chats: { ...state.chats, [chatId]: withTurns(item, changed) } };
    });
  },
  setTurns: (projectName, chatId, turns) => {
    const item = get().chats[chatId];
    if (get().projectName !== projectName || !item || item.turns) {
      return;
    }
    set({ chats: { ...get().chats, [chatId]: withTurns(item, turns) } });
  },
  dropTurns: (chatId) => {
    const item = get().chats[chatId];
    if (!item) {
      return;
    }
    const chats = { ...get().chats };
    if (item.saved) {
      chats[chatId] = { ...item, turns: null };
    } else {
      delete chats[chatId];
    }
    set({ chats });
  },
  removeChat: (chatId) => {
    const chats = { ...get().chats };
    delete chats[chatId];
    set({ chats });
  },
  markSaved: (projectName, chatId, turns) => {
    if (get().projectName !== projectName) {
      return;
    }
    let item: ChatItem = { title: '', questionCount: 0, turns: null, saved: true };
    const found = get().chats[chatId];
    if (found) {
      item = { ...found, saved: true };
    }
    if (!item.turns) {
      item = { ...withTurns(item, turns), turns: null };
    }
    set({ chats: { ...get().chats, [chatId]: item } });
  },
  clearChats: (projectName) => {
    set({ projectName, canSave: null, chats: {} });
  },
  setChatList: (projectName, canSave, items) => {
    if (get().projectName !== projectName) {
      return;
    }
    const chats: ChatItemsById = {};
    for (const item of items) {
      chats[item.chatId] = { title: item.title, questionCount: item.turnCount, turns: null, saved: true };
    }
    // Chats already here keep their turns.
    for (const [chatId, item] of Object.entries(get().chats)) {
      let saved = item.saved;
      if (chats[chatId]) {
        saved = true;
      }
      chats[chatId] = { ...item, saved };
    }
    set({ canSave, chats });
  },
}));

// The turns of a chat, or none when it has none loaded.
export const turnsOf = (item: ChatItem | undefined): ChatTurn[] => {
  if (!item || !item.turns) {
    return NO_TURNS;
  }
  return item.turns;
};
