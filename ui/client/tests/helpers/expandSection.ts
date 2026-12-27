import { act, fireEvent, screen } from '@testing-library/react';

// Opens a folded panel section, like Repositories or Chats.
export const expandSection = async (title: string) => {
  await act(async () => {
    fireEvent.click(screen.getByRole('button', { name: `Expand ${title}` }));
  });
};
