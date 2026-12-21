import { act, cleanup, fireEvent, render, screen, within } from '@testing-library/react';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { chatTabNames, fakeLayoutSize, layoutOf, serveChats, shownChat } from './helpers/chatLayout';
import { expandSection } from './helpers/expandSection';
import { mockApiCall } from './helpers/mockApiCall';

// The left panel shows only the Chats part here.
vi.mock('../src/components/project/ProjectTreeView', async () => {
  const { SavedChatsList } = await import('../src/components/project/SavedChatsList');
  return {
    ProjectTreeView: ({
      onSelectItem,
    }: {
      onSelectItem: (rawId: string | undefined) => void,
    }) => {
      return <SavedChatsList onSelectItem={onSelectItem} />;
    },
  };
});

const { CHATS_TITLE } = await import('../src/components/project/SavedChatsList');
const { useChatStore } = await import('../src/stores/useChatStore');

const ONE = 'chat-2026-12-07T10-15-00-123-A5H9';
const TWO = 'chat-2026-12-07T11-00-00-000-ZZ11';

const turn = (question: string, answer: string) => {
  return {
    question,
    answer,
    tokens: { estimate: { prompt: 10, pieces: 5, project: null, history: null, answer: 2 }, real: null },
    pieces: [],
    answerState: 'done',
    error: null,
    sentPairs: 0,
    promptPairs: 0,
  };
};

let getJson: ReturnType<typeof vi.fn>;
let deleteJson: ReturnType<typeof vi.fn>;

beforeAll(() => {
  fakeLayoutSize();
});

beforeEach(() => {
  vi.clearAllMocks();
  ({ getJson, deleteJson } = mockApiCall());
  serveChats(getJson, true, {
    [ONE]: { title: 'what is an agent?', turns: [turn('what is an agent?', 'A gas.')] },
    [TWO]: { title: 'how to run?', turns: [turn('how to run?', 'Press Run.')] },
  });
});

afterEach(() => {
  cleanup();
  useChatStore.getState().clearChats('');
});

// Opens the project, then the chat with this title in its tab.
const openChat = async (title: string) => {
  render(layoutOf('P', 0));
  await act(async () => {});
  await expandSection(CHATS_TITLE);
  await act(async () => {
    fireEvent.click(within(screen.getByRole('list', { name: CHATS_TITLE })).getByText(title));
  });
};

const clickTabDelete = async () => {
  await act(async () => {
    fireEvent.click(within(shownChat()).getByRole('button', { name: 'Delete chat' }));
  });
};

const answerQuestion = async (answer: string) => {
  await act(async () => {
    fireEvent.click(screen.getByRole('button', { name: answer }));
  });
};

describe('the Delete chat button in the chat tab', () => {
  it('asks first and deletes nothing until answered', async () => {
    await openChat('what is an agent?');

    await clickTabDelete();

    screen.getByText('Delete this chat?');
    expect(deleteJson).not.toHaveBeenCalled();
    expect(Object.keys(useChatStore.getState().chats).sort()).toEqual([ONE, TWO]);
  });

  it('No keeps the chat and its tab', async () => {
    await openChat('what is an agent?');

    await clickTabDelete();
    await answerQuestion('No');

    expect(deleteJson).not.toHaveBeenCalled();
    expect(chatTabNames()).toEqual(['what is an agent?']);
    expect(Object.keys(useChatStore.getState().chats).sort()).toEqual([ONE, TWO]);
  });

  it('Yes deletes the file, takes the chat off the store and closes its tab', async () => {
    deleteJson.mockResolvedValue({ chatId: ONE });
    await openChat('what is an agent?');

    await clickTabDelete();
    await answerQuestion('Yes');

    expect(deleteJson.mock.calls[0][0]).toBe(`/llm/chats/P/${ONE}`);
    expect(chatTabNames()).toEqual([]);
    expect(Object.keys(useChatStore.getState().chats)).toEqual([TWO]);
  });

  it('the list has no delete buttons', async () => {
    await openChat('what is an agent?');

    expect(within(screen.getByRole('list', { name: CHATS_TITLE })).queryByRole('button', { name: 'Delete chat' })).toBeNull();
  });
});
