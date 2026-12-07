import { act, cleanup, fireEvent, render, screen, within } from '@testing-library/react';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { ask, chatTabNames, fakeLayoutSize, isSelected, layoutOf, openStream, shownChat, streams, tabButton } from './helpers/chatLayout';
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

const { NEW_CHAT_TEXT } = await import('../src/components/chat/chatTexts');
const { useChatStore } = await import('../src/stores/useChatStore');

let postJsonLines: ReturnType<typeof vi.fn>;

beforeAll(() => {
  fakeLayoutSize();
});

beforeEach(() => {
  vi.clearAllMocks();
  ({ postJsonLines } = mockApiCall());
});

afterEach(() => {
  cleanup();
  useChatStore.getState().clearChats('');
});

// The "new chat" icon button in the Chats part of the left panel.
const clickNewChat = async () => {
  await act(async () => {
    fireEvent.click(screen.getByRole('button', { name: NEW_CHAT_TEXT }));
  });
};

describe('chat tabs in the project layout', () => {
  it('the header button opens a chat tab, then selects the last one used', async () => {
    streams(postJsonLines, [{ kind: 'done' }]);
    const { rerender } = render(layoutOf('P', 0));
    expect(chatTabNames()).toEqual([]);

    rerender(layoutOf('P', 1));
    expect(chatTabNames()).toEqual(['Chat']);
    await ask('one');
    await clickNewChat();
    expect(chatTabNames()).toEqual(['one', 'Chat']);
    fireEvent.click(tabButton('one'));

    rerender(layoutOf('P', 2));

    expect(chatTabNames()).toEqual(['one', 'Chat']);
    expect(isSelected(tabButton('one'))).toBe(true);
  });

  it('New chat opens a new selected tab and keeps the old one', async () => {
    streams(postJsonLines, [{ kind: 'token', text: 'A gas.' }, { kind: 'done' }]);
    const { rerender } = render(layoutOf('P', 0));
    rerender(layoutOf('P', 1));
    await ask('what is an agent?');

    await clickNewChat();

    expect(chatTabNames()).toEqual(['what is an agent?', 'Chat']);
    expect(isSelected(tabButton('Chat'))).toBe(true);
    expect(within(shownChat()).queryByText('A gas.')).toBeNull();
    expect(Object.values(useChatStore.getState().chats).map((item) => item.questionCount)).toEqual([1, 0]);
  });

  it('names the tab after the start of the first question', async () => {
    streams(postJsonLines, [{ kind: 'done' }]);
    streams(postJsonLines, [{ kind: 'done' }]);
    const { rerender } = render(layoutOf('P', 0));
    rerender(layoutOf('P', 1));

    await ask('how do I run a long workflow with many steps?');
    await ask('and then?');

    expect(chatTabNames()).toEqual(['how do I run a long workflow w...']);
  });

  it('closing a chat tab drops its chat from the store', async () => {
    streams(postJsonLines, [{ kind: 'done' }]);
    const { rerender } = render(layoutOf('P', 0));
    rerender(layoutOf('P', 1));
    await ask('one');
    expect(Object.keys(useChatStore.getState().chats)).toHaveLength(1);

    await act(async () => {
      fireEvent.click(tabButton('one').querySelector('[title="Close"]')!);
    });

    expect(chatTabNames()).toEqual([]);
    expect(useChatStore.getState().chats).toEqual({});
  });

  it('opening another project closes all chat tabs and empties the store', async () => {
    streams(postJsonLines, [{ kind: 'done' }]);
    const { rerender } = render(layoutOf('P', 0));
    rerender(layoutOf('P', 1));
    await ask('one');
    await clickNewChat();

    rerender(layoutOf('OTHER', 1));

    expect(chatTabNames()).toEqual([]);
    expect(useChatStore.getState().chats).toEqual({});
  });

  it('one tab streams while another asks and reads its own answer', async () => {
    const slow = openStream(postJsonLines);
    streams(postJsonLines, [{ kind: 'token', text: 'Hi.' }, { kind: 'done' }]);
    const { rerender } = render(layoutOf('P', 0));
    rerender(layoutOf('P', 1));
    await ask('one');
    act(() => slow.send({ kind: 'token', text: 'Slow' }));
    within(shownChat()).getByRole('button', { name: 'Stop' });

    await clickNewChat();
    await ask('two');

    within(shownChat()).getByText('Hi.');
    expect(within(shownChat()).queryByText('Slow')).toBeNull();
    expect(postJsonLines.mock.calls[1][1].history).toBeUndefined();
    await act(async () => {
      slow.send({ kind: 'token', text: ' answer' });
      slow.send({ kind: 'done' });
      slow.end();
    });
    fireEvent.click(tabButton('one'));
    within(shownChat()).getByText('Slow answer');
    within(shownChat()).getByRole('button', { name: 'Ask' });
    const answers = Object.values(useChatStore.getState().chats).map((item) => {
      return item.turns![0].answer;
    });
    expect(answers).toEqual(['Slow answer', 'Hi.']);
  });
});
