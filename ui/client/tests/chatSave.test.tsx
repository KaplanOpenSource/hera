import { act, cleanup, fireEvent, render, within } from '@testing-library/react';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { ask, chatTabNames, fakeLayoutSize, layoutOf, openStream, serveChats, shownChat, streams, tabButton } from './helpers/chatLayout';
import { mockApiCall } from './helpers/mockApiCall';

vi.mock('../src/components/project/ProjectTreeView', () => ({
  ProjectTreeView: () => null,
}));

const { NOT_SAVED_TEXT } = await import('../src/components/chat/chatTexts');
const { useChatStore } = await import('../src/stores/useChatStore');

let getJson: ReturnType<typeof vi.fn>;
let putJson: ReturnType<typeof vi.fn>;
let postJsonLines: ReturnType<typeof vi.fn>;

beforeAll(() => {
  fakeLayoutSize();
});

beforeEach(() => {
  vi.clearAllMocks();
  ({ getJson, putJson, postJsonLines } = mockApiCall());
  putJson.mockResolvedValue({ chatId: 'saved' });
});

afterEach(() => {
  cleanup();
  useChatStore.getState().clearChats('');
});

// Opens project P with one new chat tab, once its chat list came.
const openChatTab = async (canSave: boolean) => {
  serveChats(getJson, canSave, {});
  const view = render(layoutOf('P', 0));
  await act(async () => {});
  view.rerender(layoutOf('P', 1));
  return view;
};

// The chat id and turns of each save call.
const saves = () => {
  return putJson.mock.calls.map((call) => {
    const parts = (call[0] as string).split('/');
    return { project: parts[3], chatId: parts[4], turns: call[1].turns };
  });
};

describe('saving chats', () => {
  it('lists the saved chats on project open and opens no chat tab', async () => {
    serveChats(getJson, true, { 'chat-2026-12-07T10-15-00-123-A5H9': { title: 'one', turns: [{}] } });
    render(layoutOf('P', 0));
    await act(async () => {});

    expect(getJson.mock.calls[0][0]).toBe('/llm/chats/P');
    expect(chatTabNames()).toEqual([]);
    expect(useChatStore.getState().canSave).toBe(true);
    expect(useChatStore.getState().chats).toEqual({ 'chat-2026-12-07T10-15-00-123-A5H9': { title: 'one', questionCount: 1, turns: null, saved: true } });
  });

  it('saves the whole chat after the answer is done, with the new token shape', async () => {
    streams(postJsonLines, [
      { kind: 'prompt_estimate', prompt_tokens: 130, pieces_tokens: 100, project_tokens: null, history_tokens: null },
      { kind: 'token', text: 'A gas.' },
      { kind: 'usage', prompt_tokens: 120, answer_tokens: 3 },
      { kind: 'done' },
    ]);
    await openChatTab(true);
    await ask('what is an agent?');

    expect(saves()).toHaveLength(1);
    const [save] = saves();
    expect(save.project).toBe('P');
    expect(save.chatId).toMatch(/^chat-/);
    expect(save.turns).toMatchObject([{
      question: 'what is an agent?',
      answer: 'A gas.',
      answerState: 'done',
      tokens: {
        estimate: { prompt: 130, pieces: 100, project: null, history: null, answer: 1 },
        real: { prompt: 120, answer: 3 },
      },
    }]);
    expect(useChatStore.getState().chats[save.chatId]).toMatchObject({ title: 'what is an agent?', questionCount: 1, saved: true });
  });

  it('saves after an error and after a cut stream, never while running', async () => {
    streams(postJsonLines, [{ kind: 'error', error: 'bad' }]);
    streams(postJsonLines, [{ kind: 'token', text: 'half' }]);
    await openChatTab(true);

    await ask('one');
    await ask('two');

    expect(saves().map((save) => save.turns[save.turns.length - 1].answerState)).toEqual(['error', 'cut']);
  });

  it('saves once when Stop is pressed', async () => {
    const stream = openStream(postJsonLines);
    await openChatTab(true);
    await ask('one');
    act(() => stream.send({ kind: 'token', text: 'Half' }));
    expect(saves()).toHaveLength(0);

    await act(async () => {
      fireEvent.click(within(shownChat()).getByRole('button', { name: 'Stop' }));
    });
    await act(async () => stream.end());

    expect(saves()).toHaveLength(1);
    expect(saves()[0].turns[0]).toMatchObject({ answer: 'Half', answerState: 'stopped' });
  });

  it('closing a tab with a running answer stops it, saves it, then drops its turns', async () => {
    const stream = openStream(postJsonLines);
    await openChatTab(true);
    await ask('one');
    act(() => stream.send({ kind: 'token', text: 'Half' }));

    await act(async () => {
      fireEvent.click(tabButton('one').querySelector('[title="Close"]')!);
    });

    expect(saves()).toHaveLength(1);
    expect(saves()[0].turns[0]).toMatchObject({ answer: 'Half', answerState: 'stopped' });
    expect(chatTabNames()).toEqual([]);
    expect(useChatStore.getState().chats).toEqual({ [saves()[0].chatId]: { title: 'one', questionCount: 1, turns: null, saved: true } });
  });

  it('opening another project saves a running answer under the old project', async () => {
    openStream(postJsonLines);
    const view = await openChatTab(true);
    await ask('one');

    view.rerender(layoutOf('OTHER', 1));

    expect(saves()).toHaveLength(1);
    expect(saves()[0].project).toBe('P');
    expect(useChatStore.getState().chats).toEqual({});
  });

  it('when the project cannot save, warns above the prompt box and does not save', async () => {
    streams(postJsonLines, [{ kind: 'token', text: 'A gas.' }, { kind: 'done' }]);
    await openChatTab(false);

    within(shownChat()).getByText(NOT_SAVED_TEXT);
    await ask('one');

    within(shownChat()).getByText('A gas.');
    expect(putJson).not.toHaveBeenCalled();
  });
});
