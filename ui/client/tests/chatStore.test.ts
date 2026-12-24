// @vitest-environment node
import { describe, it, expect, afterEach } from 'vitest';
import { LlmChatKind } from '../src/api/ServerApi';
import { ChatTurn } from '../src/objects/ChatTurn';
import { useChatStore } from '../src/stores/useChatStore';

const turnOf = (question: string): ChatTurn => {
  return { question, answer: '' } as ChatTurn;
};

afterEach(() => {
  useChatStore.getState().clearChats('');
});

describe('useChatStore chats', () => {
  it('keeps each chat apart, with its title and question count', () => {
    const store = useChatStore.getState();
    store.addChat('chat-a');
    store.addChat('chat-b');
    store.updateChat('chat-a', (chat) => chat.withQuestion('one', 0));
    store.updateChat('chat-b', (chat) => chat.withQuestion('two', 0));
    store.updateChat('chat-a', (chat) => chat.withMessage({ kind: LlmChatKind.Token, text: 'A gas.' }));

    const chats = useChatStore.getState().chats;
    expect(chats['chat-a']).toMatchObject({ title: 'one', questionCount: 1, saved: false });
    expect(chats['chat-a'].turns).toMatchObject([{ question: 'one', answer: 'A gas.' }]);
    expect(chats['chat-b'].turns).toMatchObject([{ question: 'two', answer: '' }]);
  });

  it('ignores a change to a chat not in the list', () => {
    useChatStore.getState().updateChat('chat-gone', (chat) => chat.withQuestion('late', 0));

    expect(useChatStore.getState().chats).toEqual({});
  });

  it('drops a chat never saved, and keeps a saved one without turns', () => {
    const store = useChatStore.getState();
    store.clearChats('P');
    store.addChat('chat-new');
    store.addChat('chat-kept');
    store.updateChat('chat-kept', (chat) => chat.withQuestion('one', 0));
    store.markSaved('P', 'chat-kept', useChatStore.getState().chats['chat-kept'].turns!);

    store.dropTurns('chat-new');
    store.dropTurns('chat-kept');

    expect(useChatStore.getState().chats).toEqual({ 'chat-kept': { title: 'one', questionCount: 1, turns: null, saved: true } });
  });

  it('ignores a change to a chat whose turns were dropped', () => {
    const store = useChatStore.getState();
    store.clearChats('P');
    store.setChatList('P', true, [{ chatId: 'chat-a', title: 'one', turnCount: 2 }]);

    store.updateChat('chat-a', (chat) => chat.withQuestion('late', 0));

    expect(useChatStore.getState().chats['chat-a'].turns).toBeNull();
  });

  it('adds back a chat whose save ended after its tab closed', () => {
    const store = useChatStore.getState();
    store.clearChats('P');

    store.markSaved('P', 'chat-a', [turnOf('one'), turnOf('two')]);
    store.markSaved('Q', 'chat-b', [turnOf('one')]);

    expect(useChatStore.getState().chats).toEqual({ 'chat-a': { title: 'one', questionCount: 2, turns: null, saved: true } });
  });

  it('loads turns once, only for the same project', () => {
    const store = useChatStore.getState();
    store.clearChats('P');
    store.setChatList('P', true, [{ chatId: 'chat-a', title: 'one', turnCount: 1 }]);

    store.setTurns('Q', 'chat-a', [turnOf('wrong')]);
    expect(useChatStore.getState().chats['chat-a'].turns).toBeNull();
    store.setTurns('P', 'chat-a', [turnOf('one')]);
    store.setTurns('P', 'chat-a', [turnOf('again')]);

    expect(useChatStore.getState().chats['chat-a'].turns).toMatchObject([{ question: 'one' }]);
  });

  it('lists the server chats, keeps open ones, and skips a list for another project', () => {
    const store = useChatStore.getState();
    store.clearChats('P');
    store.addChat('chat-open');

    store.setChatList('Q', true, [{ chatId: 'chat-q', title: 'q', turnCount: 1 }]);
    store.setChatList('P', false, [{ chatId: 'chat-a', title: 'one', turnCount: 3 }]);

    const state = useChatStore.getState();
    expect(state.canSave).toBe(false);
    expect(Object.keys(state.chats).sort()).toEqual(['chat-a', 'chat-open']);
    expect(state.chats['chat-a']).toEqual({ title: 'one', questionCount: 3, turns: null, saved: true });
    expect(state.chats['chat-open'].turns).toEqual([]);
  });

  it('removes a chat and clears all', () => {
    const store = useChatStore.getState();
    store.addChat('chat-a');
    store.addChat('chat-b');

    store.removeChat('chat-a');
    expect(Object.keys(useChatStore.getState().chats)).toEqual(['chat-b']);

    store.clearChats('P');
    expect(useChatStore.getState().chats).toEqual({});
  });
});
